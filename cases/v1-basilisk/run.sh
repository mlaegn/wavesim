#!/bin/bash
# Run V1 (docs/3d-box.md) in Basilisk at one refinement level, guarded as cases/v1-steep/run.sh
# is, so the laptop stays quiet:
#
#   cases/v1-basilisk/run.sh 11 3600        # level (258 m / 2^level cells), wall-clock limit in s
#   cases/v1-basilisk/run.sh 10 3600 --3d   # the 3D strip of v1-3d.c, from the 2D run's state
#   cases/v1-basilisk/run.sh 9 3600 --peel 20   # v1-peel.c, depth lines at 20°, from the 2D
#                                               # run's state at level 10 (one more, same cells)
#   cases/v1-basilisk/run.sh 10 18000 --peel 20 full   # turned along the whole slope, whole
#                                                      # tank from t = 0 (0.252 m cells)
#   cases/v1-basilisk/run.sh 12 3600 --pool 9.5 13 6:0.96   # pool.c: frames from 9.5 s, to
#                                                           # 13 s, a ramp of 1 in 6 to 0.96 m
#   cases/v1-basilisk/run.sh 12 3600 --pool 9.5 13 coarse:10:10:165:195 6:0.96
#                       # the same, 0.252 m cells until 10 s and outside x 165-195 m after
#   cases/v1-basilisk/run.sh 12 36000 --pool-peel 20 10 12.4 coarse:10:10:165:195 6:0.96
#                       # pool-peel.c: that floor in 3D, depth lines at 20°, the same coarse cells
#   cases/v1-basilisk/run.sh 11 50400 --basin-peel 66 7.5 11.5 band:95:130 6:0.92
#                       # basin-peel.c: basin A big's reef at 66°, the band fine from 7.5 s, to
#                       # 11.5 s; RESUME=1 in front starts again from the run's last saved state
#
# Basilisk must be built in out/basilisk/basilisk/src (see v1.c). The case is compiled and run
# in Docker on one core, in out/basilisk-v1-L<level>/ (out/basilisk-v1-3d-L<level>/ for --3d,
# which needs the 2D run at that level first; out/basilisk-v1-peel<angle>-L<level>/ for --peel,
# which needs the 2D run at level + 1; out/basilisk-v1-peel<angle>-full-L<level>/ for --peel
# <angle> full, which needs nothing; out/basilisk-pool-<ramps>-L<level>/ for --pool, e.g.
# basilisk-pool-6to0.96-L12; out/basilisk-pool-peel<angle>-<ramps>-L<level>/ for --pool-peel,
# with c<level>at<time> in the name for a coarse: argument). In a worktree, out/ is the main checkout's: the Basilisk build is
# there, and the results outlive the worktree. Every 30 s a watchdog reads macOS's
# thermal state and stops the run at anything above nominal, or once the limit has passed;
# caffeinate keeps the Mac awake only while this script runs. Exit status: 0 finished,
# 2 stopped by heat, 3 by time, 4 the case failed (its exit code is in <case>/exit).
set -euo pipefail

level=${1:?refinement level}
limit=${2:?wall-clock limit in seconds}
dims=${3:-}
angle=${4:-}
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
out="$(cd "$(git -C "$root" rev-parse --path-format=absolute --git-common-dir)/.." && pwd)/out"
src=v1 tag="" args=$level state_file="" prefix=basilisk-v1
tagged='s/-coarse:([0-9]+):([0-9.]+):[^-]*/-c\1at\2/; s/:/to/g' # coarse:10:10:165:195 -> c10at10
if [ "$dims" = --pool ]; then
    shift 3
    [ $# -ge 3 ] || { echo "--pool FRAMES_FROM END_TIME run:depth [run:depth ...]" >&2; exit 1; }
    src=pool prefix=basilisk-pool args="$level $*"
    shift 2
    tag=$(printf -- '-%s' "$@" | sed -E "$tagged")
elif [ "$dims" = --pool-peel ]; then
    shift 3
    [ $# -ge 4 ] || { echo "--pool-peel ANGLE FRAMES_FROM END_TIME [coarse:LEVEL:UNTIL:X0:X1] run:depth [...]" >&2; exit 1; }
    src=pool-peel prefix=basilisk-pool-peel args="$level $*"
    angle=$1
    shift 3
    tag="$angle$(printf -- '-%s' "$@" | sed -E "$tagged")"
elif [ "$dims" = --basin-peel ]; then
    shift 3
    [ $# -ge 5 ] || { echo "--basin-peel ANGLE T0 END_TIME band:S0:S1 run:depth [...]" >&2; exit 1; }
    src=basin-peel prefix=basin-peel args="$level $*"
    tag=$1
elif [ "$dims" = --3d ]; then
    src=v1-3d tag=-3d state_file="$out/basilisk-v1-L$level/state-14.500.bin"
elif [ "$dims" = --peel ]; then
    angle=${angle:?angle in degrees}
    src=v1-peel
    if [ "${5:-}" = full ]; then # turned along the whole slope, from t = 0: no state
        tag=-peel$angle-full args="$level $angle full"
    else
        tag=-peel$angle args="$level $angle"
        state_file="$out/basilisk-v1-L$((level + 1))/state-12.000.bin"
    fi
fi
case_dir="$out/$prefix$tag-L$level"
image=opencfd/openfoam-default:2512
name="$prefix$tag-L$level"
thermal="$out/foam-tools/thermal"

caffeinate -is -w $$ &

if [ ! -x "$thermal" ]; then
    mkdir -p "$(dirname "$thermal")"
    swiftc -O "$root/cases/v1-steep/thermal.swift" -o "$thermal"
fi
# Whether the case's container is running. Not `docker ps ... | grep -q .`: under pipefail, grep
# leaving early can fail the pipe while the container runs, which would end the watchdog and leave
# the case running with nothing watching the heat.
running() { [ -n "$(docker ps -q --filter "name=^${name}$")" ]; }

docker info >/dev/null 2>&1 || {
    open -a OrbStack
    for _ in $(seq 1 30); do docker info >/dev/null 2>&1 && break; sleep 2; done
}
if running; then
    echo "a container named $name is already running" >&2
    exit 1
fi

if [ "${RESUME:-}" = 1 ]; then
    # Only a case that saves its state can resume (basin-peel.c); its output stays.
    [ -f "$case_dir/restart" ] || { echo "no saved state in $case_dir to resume from" >&2; exit 1; }
    rm -f "$case_dir/exit"
else
    rm -rf "$case_dir"
fi
mkdir -p "$case_dir"
cp "$here/$src.c" "$here"/*.h "$case_dir/"
if [ -n "$state_file" ]; then
    cp "$state_file" "$case_dir/state.bin"
fi
# Basilisk's qcc finds its headers where it was built, so the build is mounted at that path.
# Memory: 4 GB, but 10 GB for pool-peel.c, whose fine phase may hold 3 million cells or more at
# about 2 kB each (OrbStack's VM has 16 GB, the Mac 32). Still one core.
mem=4g
[ "$src" = pool-peel ] || [ "$src" = basin-peel ] && mem=10g
docker run -d --rm --name "$name" --cpus 1 -m $mem \
    -v "$out/basilisk:/bas:ro" -v "$case_dir:/case" "$image" \
    bash -c "export BASILISK=/bas/basilisk/src PATH=/bas/basilisk/src:\$PATH; cd /case &&
             qcc -O2 -Wall -disable-dimensions $src.c -o $src -lm > log.build 2>&1 &&
             { ./$src $args > log.out 2> log.err; echo \$? > exit; }" >/dev/null
log="$case_dir/watchdog.log"
start=$(date +%s)
echo "$(date '+%F %T') started $name, limit ${limit}s" | tee -a "$log"
status=0
# `|| true` on docker stop: the case may finish between the check and the stop, and that must
# not end the script before its summary line.
while running; do
    state=$("$thermal" 2>/dev/null || echo unreadable)
    elapsed=$(( $(date +%s) - start ))
    sim=$( (tail -1 "$case_dir/log" 2>/dev/null || true) | cut -d' ' -f2)
    echo "$(date '+%F %T') ${elapsed}s thermal=$state sim_time=${sim:-0}" >> "$log"
    if [ "$state" != nominal ]; then
        echo "$(date '+%F %T') thermal state $state: stopping" | tee -a "$log"
        docker stop -t 5 "$name" >/dev/null || true; status=2; break
    fi
    if [ "$elapsed" -gt "$limit" ]; then
        echo "$(date '+%F %T') over ${limit}s: stopping" | tee -a "$log"
        docker stop -t 5 "$name" >/dev/null || true; status=3; break
    fi
    sleep 30
done
if [ $status = 0 ] && [ "$(cat "$case_dir/exit" 2>/dev/null || echo none)" != 0 ]; then
    echo "$(date '+%F %T') the case did not finish: exit code $(cat "$case_dir/exit" 2>/dev/null || echo 'not written (build failed or container killed)')" | tee -a "$log"
    status=4
fi
echo "$(date '+%F %T') ended after $(( $(date +%s) - start ))s, status $status; containers left: $(docker ps -q | wc -l | tr -d ' ')" | tee -a "$log"
exit $status
