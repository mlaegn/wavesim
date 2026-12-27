use std::path::PathBuf;
use std::process::ExitCode;

use clap::{Parser, Subcommand, ValueEnum};
use wavesim::ocean::line;
use wavesim::pool::{
    Design, ExportOptions, Knob, PoolBed, PoolOptions, PoolSpec, Section, SectionOptions, design,
    estimate_pool, export, measure, run_pool, run_pool_spec,
};
use wavesim::slice::{Case, SliceOptions, Start, run_slice, solitary};
use wavesim::{Bed, Error, HandoffLine, RunOptions, estimate_seconds, human, layout};

/// The made-up seabeds a slice can break on.
#[derive(Clone, Copy, PartialEq, Eq, ValueEnum)]
enum SliceCase {
    /// A plane slope rising 1 in 22
    Gentle,
    /// A plane slope rising 1 in 15, then a shallow shelf
    Steep,
    /// A 1 in 10 ramp onto a reef shelf 0.12 of the offshore depth deep
    Reef,
    /// A made-up wave pool: the ramps given by --ramp, then a flat reef shelf (--shelf)
    Pool,
}

/// How the run is scheduled by the operating system.
#[derive(Clone, Copy, PartialEq, Eq, ValueEnum)]
enum Priority {
    /// Keep the run on the efficiency cores (macOS): quieter and cooler, but slower.
    Background,
    /// Let the system schedule it like any other program.
    Normal,
}

#[derive(Parser)]
#[command(name = "wavesim", version, about = "Nearshore wave solver")]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Run a swell over a bed file and write frames.
    Run {
        /// Bed file header, e.g. data/pipeline.json
        bed: PathBuf,
        /// Wave height, trough to crest, in metres at the wave-maker
        #[arg(long, default_value_t = 1.0)]
        height: f64,
        /// Wave period in seconds
        #[arg(long, default_value_t = 14.0)]
        period: f64,
        /// Still-water level in metres above mean sea level
        #[arg(long, default_value_t = 0.0, allow_negative_numbers = true)]
        tide: f64,
        /// Simulated seconds (default: long enough for the swell to reach the shore and
        /// break four times)
        #[arg(long)]
        duration: Option<f64>,
        /// Seconds between output frames
        #[arg(long, default_value_t = 2.0)]
        frame_interval: f64,
        /// Manning roughness in s/m^(1/3); 0 switches friction off
        #[arg(long, default_value_t = 0.0)]
        manning: f64,
        /// Dispersive (Serre-Green-Naghdi) equations; `false` runs plain shallow water,
        /// where tall waves steepen into shocks
        #[arg(long, default_value_t = true, action = clap::ArgAction::Set)]
        dispersive: bool,
        /// Follow breaking fronts and give them an eddy viscosity, so broken waves lose height
        /// on the way to the shore. Experimental: at Coxos in 2D it breaks the reef
        /// early (docs/ocean/surf-zone.md)
        #[arg(long)]
        breaking_viscosity: bool,
        /// Plain shallow water shoreward of the break line of an earlier run (its folder), which
        /// must have had the same bed, swell and tide without this or the breaking viscosity, so
        /// broken waves dissipate as shocks. Experimental (docs/ocean/surf-zone.md)
        #[arg(long, value_name = "RUN")]
        shallow_inside: Option<PathBuf>,
        /// Run everything on the bed's own cells, on one grid, instead of carrying the swell
        /// across the shelf on cells twice as large and running only the reef on the bed's cells
        #[arg(long)]
        single: bool,
        /// Threads for the solver, at most half the machine's cores (0 = that limit). The
        /// default of 4 keeps a laptop cool; the results are identical for any number.
        #[arg(long, default_value_t = 4)]
        threads: usize,
        /// The most wall-clock minutes a run may take. A run estimated to take longer is refused
        /// before it starts, and a run that takes longer anyway stops there and keeps what it
        /// has, as a valid shorter run (0 = no limit)
        #[arg(long, default_value_t = 12.0)]
        max_minutes: f64,
        /// Scheduling priority; `background` (the default) keeps the run on macOS's
        /// efficiency cores
        #[arg(long, value_enum, default_value_t = Priority::Background)]
        priority: Priority,
        /// Save one line of the sea, y metres along the shore, when the first crest of the
        /// settled sea passes --handoff-depth on it, for `wavesim slice --handoff-file`; give it
        /// several times for several lines
        #[arg(long)]
        handoff_y: Vec<f64>,
        /// The depth of the hand-off point on the --handoff-y lines, in metres
        #[arg(long, default_value_t = 9.0)]
        handoff_depth: f64,
        /// Output directory (default: out/<bed name>)
        #[arg(long)]
        out: Option<PathBuf>,
    },
    /// Break one wave over a made-up seabed, seen side-on, with the full shape of its lip, and
    /// write it for the viewer's side view.
    Slice {
        /// The seabed
        #[arg(value_enum, default_value_t = SliceCase::Reef)]
        case: SliceCase,
        /// Offshore water depth in metres
        #[arg(long, default_value_t = 8.0)]
        depth: f64,
        /// The wave's height above still water in metres (default: 0.3 of the depth)
        #[arg(long)]
        height: Option<f64>,
        /// Surface nodes no closer than this where the water is shallow, in metres (default:
        /// 0.05 of the depth). Halving it makes a run about ten times longer
        #[arg(long)]
        finest: Option<f64>,
        /// A frame every this many steps; steps shorten as the lip forms, so frames crowd
        /// where the wave breaks
        #[arg(long, default_value_t = 4)]
        frame_every: usize,
        /// The most wall-clock minutes the run may take. A run its first steps say would take
        /// longer is refused, and one that takes longer anyway stops there and keeps what it has
        /// (0 = no limit). Slices use one efficiency core, so they are slow but stay cool; the
        /// three seabeds take 8 to 27 minutes
        #[arg(long, default_value_t = 30.0)]
        max_minutes: f64,
        /// Scheduling priority; `background` (the default) keeps the run on macOS's
        /// efficiency cores
        #[arg(long, value_enum, default_value_t = Priority::Background)]
        priority: Priority,
        /// Carry the wave with the main model until its crest is over water this deep, in
        /// metres, then hand it to the slice solver for the break: the slice then covers only
        /// the last stretch, which is cheaper
        #[arg(long)]
        handoff_depth: Option<f64>,
        /// A real line of seabed, from tools/fetch_line.py, to break a swell on instead of a
        /// made-up seabed; give --height (crest to trough at the wave-maker), --period and
        /// --handoff-depth
        #[arg(long)]
        line: Option<PathBuf>,
        /// The swell's period in seconds, for --line: 14 by default for a swell along the line
        /// alone; with --handoff-file the run's own, which this must match if given
        #[arg(long)]
        period: Option<f64>,
        /// For --line: start from the wave a 2D run saved (`wavesim run --handoff-y`), e.g.
        /// out/pipeline/handoff_y511.5.json, rather than a swell along the line alone
        #[arg(long)]
        handoff_file: Option<PathBuf>,
        /// For the pool: a ramp as run:depth, e.g. 10:1.2 for a 1 in 10 slope rising to 1.2 m
        /// deep; give it again for each further ramp, from offshore inwards
        #[arg(long)]
        ramp: Vec<String>,
        /// For the pool: how long the flat shelf after the last ramp is, in metres (default:
        /// six offshore depths)
        #[arg(long)]
        shelf: Option<f64>,
        /// A finished pool run, e.g. out/pool/basin-a, to cut a section of along its wave's own
        /// path, through the break point on the row --section: the pool runs again up to the
        /// hand-off, two depths short of the reef's foot unless --handoff-depth says otherwise
        #[arg(long)]
        pool: Option<PathBuf>,
        /// For --pool: the row of the break line to cut through, in metres across the pool
        #[arg(long)]
        section: Option<f64>,
        /// For --pool: threads for running the pool again up to the hand-off, at most half the
        /// machine's cores (the slice itself uses one)
        #[arg(long, default_value_t = 4)]
        threads: usize,
        /// Output directory (default: out/slice-<case>, with -handoff-<depth> for a hand-off;
        /// for the pool the case is named from its ramps, so give --out when changing the depth
        /// or the wave on the same floor)
        #[arg(long)]
        out: Option<PathBuf>,
    },
    /// Send one wave down a wave pool: where it breaks, how fast it peels, the rides it gives, and
    /// how long the water takes to calm down. `wavesim pool design <file>` looks for a better pool.
    #[command(args_conflicts_with_subcommands = true, subcommand_negates_reqs = true)]
    Pool {
        #[command(subcommand)]
        design: Option<PoolCommand>,
        /// The pool's file, e.g. pools/basin-a.json
        #[arg(required = true)]
        spec: Option<PathBuf>,
        /// Only check the design, and say what to expect and how long a run could take
        #[arg(long)]
        check: bool,
        /// Cells this wide, in metres, instead of the file's. Half as wide takes about eight times
        /// as long
        #[arg(long)]
        cell: Option<f64>,
        /// Threads for the solver, at most half the machine's cores (0 = that limit)
        #[arg(long, default_value_t = 4)]
        threads: usize,
        /// The most wall-clock minutes the run may take, as in `wavesim run` (0 = no limit)
        #[arg(long, default_value_t = 12.0)]
        max_minutes: f64,
        /// Scheduling priority; `background` (the default) keeps the run on macOS's
        /// efficiency cores
        #[arg(long, value_enum, default_value_t = Priority::Background)]
        priority: Priority,
        /// Output directory (default: out/pool/<the pool's name>)
        #[arg(long)]
        out: Option<PathBuf>,
    },
    /// Copy a finished pool run small enough to put on a web page: wider cells, whole millimetres
    Export {
        /// Run directory, e.g. out/pool/basin-a
        run: PathBuf,
        /// Average this many cells each way into one
        #[arg(long, default_value_t = 2, value_parser = clap::value_parser!(u8).range(1..))]
        coarsen: u8,
        /// Leave out everything after this many seconds
        #[arg(long)]
        until: Option<f64>,
        /// Output directory (default: out/export/<the run's name>)
        #[arg(long)]
        out: Option<PathBuf>,
    },
    /// Measure again the tube each finished slice's lip closed, from its last frame, with its
    /// leaning ellipse, Mead & Black's vortex ratio and the lip's thickness (nothing is simulated
    /// or written)
    Tube {
        /// Slice directories, e.g. out/slice-steep
        #[arg(required = true)]
        slices: Vec<PathBuf>,
    },
    /// Print what a bed file contains.
    Info {
        /// Bed file header
        bed: PathBuf,
    },
    /// Say where and how a finished run's waves break, stretch by stretch along the shore, and
    /// write it into the run (nothing is simulated)
    Breaks {
        /// Run directory, e.g. out/pipeline
        run: PathBuf,
        /// Length of a stretch of coast in metres
        #[arg(long, default_value_t = 60.0)]
        stretch: f64,
    },
}

#[derive(Subcommand)]
enum PoolCommand {
    /// Look for a better pool: Nelder-Mead over a few of its numbers, every version run as `wavesim
    /// pool` runs it and scored against the wave wanted. Writes every try and the best pool
    Design {
        /// The design's file, e.g. pools/basin-a-design.json
        file: PathBuf,
        /// Only check it, and say where it starts and how long it could take
        #[arg(long)]
        check: bool,
        /// Threads for the solver, at most half the machine's cores (0 = that limit)
        #[arg(long, default_value_t = 4)]
        threads: usize,
        /// The most wall-clock minutes all its runs may take together (0 = no limit). A design is
        /// many runs: one too long for this is refused before it starts, and is better run on GitHub
        #[arg(long, default_value_t = 12.0)]
        max_minutes: f64,
        /// Scheduling priority; `background` (the default) keeps the runs on macOS's efficiency
        /// cores
        #[arg(long, value_enum, default_value_t = Priority::Background)]
        priority: Priority,
        /// Output directory (default: out/design/<the design's name>)
        #[arg(long)]
        out: Option<PathBuf>,
    },
    /// Measure a run's break line from its frames, as a pool run measures it at every step: for
    /// another model's run of the same pool, written out as a wavesim run (nothing is simulated)
    Measure {
        /// The run directory
        run: PathBuf,
        /// The pool's file, if the run's header does not keep it
        #[arg(long)]
        pool: Option<PathBuf>,
        /// Where to write the measures, as a run's `pool` block (default: <run>/measured.json)
        #[arg(long)]
        out: Option<PathBuf>,
        /// The front slope that counts as breaking, in degrees; a pool run's own is 30
        #[arg(long, default_value_t = 30.0)]
        steep_deg: f64,
    },
}

fn main() -> ExitCode {
    match real_main() {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("error: {e}");
            ExitCode::FAILURE
        }
    }
}

fn real_main() -> Result<(), Error> {
    match Cli::parse().command {
        Command::Info { bed } => info(&bed),
        Command::Tube { slices } => tubes(&slices),
        Command::Export {
            run,
            coarsen,
            until,
            out,
        } => {
            let opts = ExportOptions {
                coarsen: coarsen.into(),
                until,
                out,
            };
            let done = export(&run, &opts)?;
            println!(
                "{} frames on {} x {} cells, {:.1} MB",
                done.frames,
                done.nx,
                done.ny,
                done.bytes as f64 / 1e6
            );
            println!("wrote {}", done.header.display());
            Ok(())
        }
        Command::Breaks { run, stretch } => breaks(&run, stretch),
        Command::Slice {
            case,
            depth,
            height,
            finest,
            frame_every,
            max_minutes,
            priority,
            handoff_depth,
            line,
            period,
            handoff_file,
            ramp,
            shelf,
            pool,
            section,
            threads,
            out,
        } => {
            match (&pool, section) {
                (Some(run), Some(y)) => {
                    if line.is_some() || !ramp.is_empty() || shelf.is_some() || height.is_some() {
                        return Err(Error::Setup(
                            "--pool takes its floor and its wave from the pool run: leave out \
                             --line, --ramp, --shelf and --height"
                                .into(),
                        ));
                    }
                    let section = Section { y, handoff_depth };
                    return pool_section(
                        run,
                        section,
                        finest,
                        frame_every,
                        max_minutes,
                        priority,
                        threads,
                        out,
                    );
                }
                (None, None) => {}
                _ => {
                    return Err(Error::Setup(
                        "--pool and --section go together: a pool run, and the row of its break \
                         line to cut through"
                            .into(),
                    ));
                }
            }
            if case != SliceCase::Pool && (!ramp.is_empty() || shelf.is_some()) {
                return Err(Error::Setup(
                    "--ramp and --shelf shape the pool: give the pool case with them".into(),
                ));
            }
            let made_up = |case: Case| (case.name().to_string(), case.profile(depth));
            let (name, profile) = match case {
                SliceCase::Gentle => made_up(Case::Gentle),
                SliceCase::Steep => made_up(Case::Steep),
                SliceCase::Reef => made_up(Case::Reef),
                SliceCase::Pool => {
                    let bed = PoolBed::parse(&ramp, shelf)?;
                    bed.check(depth)?;
                    (bed.label(), bed.profile(depth))
                }
            };
            let height = height.unwrap_or(0.3 * depth);
            lower_priority(priority);
            let opts = SliceOptions {
                finest: finest.unwrap_or(0.05 * depth),
                frame_every: frame_every.max(1),
                out: out.unwrap_or_else(|| {
                    let name = match (&line, handoff_depth) {
                        (Some(l), _) => format!(
                            "slice-{}",
                            l.file_stem()
                                .map(|s| s.to_string_lossy())
                                .unwrap_or_default()
                        ),
                        (None, Some(d)) => format!("slice-{name}-handoff-{d}"),
                        (None, None) => format!("slice-{name}"),
                    };
                    PathBuf::from("out").join(name)
                }),
                max_wall_seconds: (max_minutes > 0.0).then_some(max_minutes * 60.0),
            };
            let start = match &line {
                Some(path) => {
                    let file = path.display();
                    match &handoff_file {
                        Some(saved) => println!(
                            "the wave saved in {}, onto the line in {file}",
                            saved.display()
                        ),
                        None => println!(
                            "a swell {height} m high and {} s long, onto the line in {file}",
                            period.unwrap_or(line::LINE_PERIOD)
                        ),
                    }
                    let source = line::Source::choose(handoff_file, handoff_depth)?;
                    line::start(path, source, height, period, opts.finest)?
                }
                None => {
                    println!(
                        "a wave {height} m high in {depth} m of water, onto the {name} seabed"
                    );
                    solitary(&name, profile, depth, height, opts.finest, handoff_depth)?
                }
            };
            slice(start, &opts)
        }
        Command::Pool {
            design:
                Some(PoolCommand::Design {
                    file,
                    check,
                    threads,
                    max_minutes,
                    priority,
                    out,
                }),
            ..
        } => pool_design(&file, check, threads, max_minutes, priority, out),
        Command::Pool {
            design:
                Some(PoolCommand::Measure {
                    run,
                    pool,
                    out,
                    steep_deg,
                }),
            ..
        } => pool_measure(&run, pool.as_deref(), out, steep_deg),
        Command::Pool {
            spec,
            check,
            cell,
            threads,
            max_minutes,
            priority,
            out,
            ..
        } => {
            let spec = spec.expect("clap asks for a pool's file");
            let mut spec = PoolSpec::read(&spec)?;
            if let Some(cell) = cell {
                spec.cell_m = cell;
                spec.check()?;
            }
            // A check runs nothing, so it has nothing to keep cool.
            let background = if check {
                cfg!(target_os = "macos") && priority == Priority::Background
            } else {
                lower_priority(priority)
            };
            let opts = PoolOptions {
                out: out.unwrap_or_else(|| PathBuf::from("out/pool").join(&spec.name)),
                threads: use_threads(threads),
                background,
                max_wall_seconds: (max_minutes > 0.0).then_some(max_minutes * 60.0),
            };
            describe(&spec, &opts);
            if check {
                return Ok(());
            }
            pool(&spec, &opts)
        }
        Command::Run {
            bed,
            height,
            period,
            tide,
            duration,
            frame_interval,
            manning,
            dispersive,
            breaking_viscosity,
            shallow_inside,
            single,
            threads,
            max_minutes,
            priority,
            handoff_y,
            handoff_depth,
            out,
        } => {
            let background = lower_priority(priority);
            let threads = use_threads(threads);
            let name = bed
                .file_stem()
                .map(|s| s.to_string_lossy().into_owned())
                .unwrap_or_else(|| "run".into());
            let opts = RunOptions {
                out: out.unwrap_or_else(|| PathBuf::from("out").join(name)),
                bed,
                height,
                period,
                tide,
                duration,
                frame_interval,
                manning,
                dispersive,
                breaking_viscosity,
                shallow_inside: None,
                nested: !single,
                threads,
                background,
                budget_seconds: (max_minutes > 0.0).then_some(max_minutes * 60.0),
                max_wall_seconds: (max_minutes > 0.0).then_some(max_minutes * 60.0),
                handoff: handoff_y
                    .iter()
                    .map(|&y| HandoffLine {
                        y,
                        depth: handoff_depth,
                    })
                    .collect(),
            };
            let mut opts = opts;
            if let Some(dir) = &shallow_inside {
                opts.shallow_inside = Some(wavesim::BreakLine::from_run(dir, &opts)?);
            }
            if let Ok(bed) = Bed::read(&opts.bed)
                && let Ok(layout) = layout(&bed, &opts)
            {
                let plan = layout.coarse;
                eprintln!(
                    "wave-maker at x = {:.0} m in {:.1} to {:.1} m of water (a sinusoid there lacks a \
                     second harmonic of {:.0}%); {:.0} simulated seconds",
                    plan.maker_x,
                    plan.maker_depth_min,
                    plan.maker_depth,
                    100.0 * plan.second_harmonic,
                    plan.duration
                );
                if let Some(f) = layout.fine {
                    let dx = bed.header.dx;
                    eprintln!(
                        "swell crosses the shelf on {} m cells; the reef runs on {dx} m cells from \
                         x = {:.0} m (the reef starts in {:.1} m of water), from t = {:.0} s",
                        2.0 * dx,
                        f.x0 as f64 * dx,
                        f.edge_depth,
                        f.start
                    );
                }
                let estimate = estimate_seconds(&bed, &opts, &layout);
                eprintln!(
                    "estimated about {} on {threads} thread(s){} (a rough guess){}",
                    human(estimate),
                    if opts.background {
                        " on the efficiency cores"
                    } else {
                        ""
                    },
                    match opts.max_wall_seconds {
                        Some(limit) if estimate <= limit => {
                            format!("; it stops by itself after {}", human(limit))
                        }
                        _ => String::new(),
                    }
                );
            }
            let mut last_decile = -1;
            let summary = wavesim::run(&opts, |p| {
                let decile = (10.0 * p.time / p.duration) as i32;
                if decile != last_decile {
                    last_decile = decile;
                    eprintln!(
                        "  t = {:6.1} s of {:.0}  ({} frames, {} steps, highest surface {:+.2} m)",
                        p.time, p.duration, p.frames, p.steps, p.max_rise
                    );
                }
            })?;
            let plan = summary.layout.coarse;
            println!(
                "wave-maker at x = {:.0} m in {:.1} m of water (wavelength about {:.0} m); \
                 sponge {} cells offshore, walls at the sides",
                plan.maker_x, plan.maker_depth, plan.wavelength, plan.sponge_offshore
            );
            println!(
                "{} frames, {} steps in {:.1} s; highest surface {:+.2} m above still water",
                summary.frames, summary.steps, summary.wall_seconds, summary.max_rise
            );
            if summary.coarse_header.is_some() {
                println!(
                    "coarse grid {} steps in {:.0} s, fine grid {} steps in {:.0} s",
                    summary.coarse_steps,
                    summary.coarse_seconds,
                    summary.fine_steps,
                    summary.fine_seconds
                );
            }
            if let Some(d) = summary.dispersion {
                println!(
                    "dispersive solves: {} ({:.1} iterations each, {} unconverged)",
                    d.solves,
                    d.iterations as f64 / d.solves.max(1) as f64,
                    d.unconverged
                );
            }
            if summary.truncated {
                println!("stopped at its time limit: a shorter run, but a complete one");
            }
            for w in &summary.warnings {
                println!("warning: {w}");
            }
            if let Some(coarse) = &summary.coarse_header {
                println!("wrote {} (the coarse run that drives it)", coarse.display());
            }
            println!("wrote {}", summary.header.display());
            Ok(())
        }
    }
}

/// Limit the solver's worker threads, if this build has any, and say how many it will use.
///
/// Never more than half the machine's cores, so a long run cannot max out a laptop: `0`
/// means that ceiling, and a larger request is brought down to it with a note. Setting
/// `WAVESIM_ALL_CORES` lifts the ceiling for someone who really wants every core.
fn use_threads(requested: usize) -> usize {
    #[cfg(feature = "parallel")]
    {
        let cores = std::thread::available_parallelism().map_or(1, |n| n.get());
        let ceiling = (cores / 2).max(1);
        let unlimited = std::env::var_os("WAVESIM_ALL_CORES").is_some();
        let wanted = if requested == 0 { ceiling } else { requested };
        let threads = if unlimited {
            wanted.min(cores)
        } else {
            wanted.min(ceiling)
        };
        if threads < wanted {
            eprintln!(
                "note: using {threads} threads, not {wanted}: this keeps a long run to half the \
                 machine's {cores} cores (set WAVESIM_ALL_CORES to lift the limit)"
            );
        }
        // Fails only if a pool already exists, in which case it stays as it is.
        let _ = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build_global();
        threads
    }
    #[cfg(not(feature = "parallel"))]
    {
        let _ = requested;
        1
    }
}

/// macOS's `taskpolicy`, by its full path: a launcher whose `PATH` lacks `/usr/sbin` (cron,
/// some IDE task runners) would otherwise not find it.
#[cfg(target_os = "macos")]
const TASKPOLICY: &str = "/usr/sbin/taskpolicy";

/// On macOS, move this process to the background class, which the scheduler keeps on the
/// efficiency cores. Returns whether it is there now. If `taskpolicy` is missing or refuses,
/// says so: the run goes on at normal priority, where it may use the performance cores, and
/// its time estimate should be for those.
fn lower_priority(priority: Priority) -> bool {
    #[cfg(target_os = "macos")]
    if priority == Priority::Background {
        let status = std::process::Command::new(TASKPOLICY)
            .args(["-b", "-p", &std::process::id().to_string()])
            .stdout(std::process::Stdio::null())
            .stderr(std::process::Stdio::null())
            .status();
        return match moved(status) {
            Ok(()) => true,
            Err(why) => {
                eprintln!(
                    "warning: could not move to the efficiency cores ({TASKPOLICY} {why}); \
                     running at normal priority, which may use the performance cores"
                );
                false
            }
        };
    }
    let _ = priority;
    false
}

/// Whether `taskpolicy` did its job, or why not.
#[cfg(target_os = "macos")]
fn moved(status: std::io::Result<std::process::ExitStatus>) -> Result<(), String> {
    match status {
        Ok(s) if s.success() => Ok(()),
        Ok(s) => Err(format!("failed: {s}")),
        Err(e) => Err(format!("could not start: {e}")),
    }
}

/// A section of a finished pool run, along its wave's own path, broken by the slice solver.
#[allow(clippy::too_many_arguments)]
fn pool_section(
    run: &std::path::Path,
    section: Section,
    finest: Option<f64>,
    frame_every: usize,
    max_minutes: f64,
    priority: Priority,
    threads: usize,
    out: Option<PathBuf>,
) -> Result<(), Error> {
    let background = lower_priority(priority);
    let threads = use_threads(threads);
    let limit = (max_minutes > 0.0).then_some(max_minutes * 60.0);
    let header = waveio::RunHeader::read(run)?;
    let depth = header.waves["pool_spec"]["depth_m"].as_f64().unwrap_or(4.0);
    let finest = finest.unwrap_or(0.05 * depth);
    let opts = SectionOptions {
        threads,
        background,
        max_wall_seconds: limit,
    };
    println!(
        "the pool in {}, again up to the hand-off on its wave's path through y = {} m",
        run.display(),
        section.y
    );
    let (start, cut) = wavesim::pool::section(run, section, finest, &opts)?;
    let p = cut.break_point;
    println!(
        "its break point there: ({:.1}, {:.1}) m, in {:.2} m of water at {:.2} s, the wave heading \
         {:.1} degrees from the modules' direction ({:.1} where the slice begins)",
        p.x_m, p.y_m, p.depth_m, p.t_s, cut.heading_deg, cut.heading_start_deg
    );
    println!(
        "handed over at ({:.1}, {:.1}) m in {:.2} m of water at {:.2} s, crest {:.2} m (the run's \
         {:.2} m), after {} of running the pool again; the break point is {:.1} m along the slice",
        cut.handoff_xy.0,
        cut.handoff_xy.1,
        cut.handoff_depth,
        cut.time,
        cut.crest,
        cut.run_crest,
        human(cut.wall_seconds),
        cut.break_at
    );
    let opts = SliceOptions {
        finest,
        frame_every: frame_every.max(1),
        out: out.unwrap_or_else(|| {
            PathBuf::from("out").join(format!("slice-{}-y{}", cut.spec.name, section.y))
        }),
        max_wall_seconds: limit,
    };
    slice(start, &opts)
}

fn slice(start: Start, opts: &SliceOptions) -> Result<(), Error> {
    let s = run_slice(start, opts)?;
    println!(
        "ended: {} after {} steps and {} (estimated {}); {} frames in {}",
        s.ended,
        s.steps,
        human(s.seconds),
        human(s.estimate),
        s.frames,
        s.dir.display()
    );
    match s.curl {
        Some(c) => println!(
            "the face stood vertical at {:.2} s, {:.1} m along, in {:.2} m of water, with the crest \
             {:.2} m above still water",
            c.time, c.x, c.depth, c.crest
        ),
        None => println!("the face never passed vertical"),
    }
    if let Some(l) = s.landing {
        println!(
            "the lip landed at {:.2} s, {:.2} m further on; the tube it closed is {:.2} m tall \
             and {:.2} m wide, {:.2} m^2 of air",
            l.time, l.throw, l.tube_height, l.tube_width, l.tube_area
        );
        if let (Some(length), Some(breadth), Some(tilt), Some(ratio)) =
            (l.tube_length, l.tube_breadth, l.tube_tilt, l.vortex_ratio)
        {
            println!(
                "as an ellipse it is {length:.2} m long and {breadth:.2} m across, its long axis \
                 at {tilt:.0} deg: vortex ratio {ratio:.2} ({})",
                intensity(ratio)
            );
        }
    }
    Ok(())
}

/// What a pool is and what to expect of it, before it runs.
fn describe(spec: &PoolSpec, opts: &PoolOptions) {
    let PoolSpec {
        length_m, width_m, ..
    } = *spec;
    println!(
        "{}: {length_m} m long and {width_m} m wide{}, {} m deep at the modules, {} m over the reef",
        spec.name,
        if spec.mirrored {
            " (half of a pool twice as wide)"
        } else {
            ""
        },
        spec.depth_m,
        spec.shelf()
    );
    println!(
        "a {} m wave from {} modules, {:.1} m/s; pistons as deep as the water would move {:.1} m",
        spec.wave.height_m,
        spec.modules.count,
        spec.speed(),
        spec.stroke()
    );
    match spec.expected_peel() {
        Some(v) => println!("along a long straight reef at this angle it would peel at {v:.1} m/s"),
        None => println!("the wave meets the reef square on: it would close out"),
    }
    for b in &spec.reef.bulges {
        println!(
            "the reef bulges {} m out at {} m across, over {} m",
            b.reach_m, b.at_m, b.width_m
        );
    }
    println!(
        "at most about {} on {} thread(s){} (a rough guess)",
        human(estimate_pool(spec, opts)),
        opts.threads,
        if opts.background {
            " on the efficiency cores"
        } else {
            ""
        }
    );
}

fn pool_design(
    file: &std::path::Path,
    check: bool,
    threads: usize,
    max_minutes: f64,
    priority: Priority,
    out: Option<PathBuf>,
) -> Result<(), Error> {
    let (d, spec) = Design::read(file)?;
    let background = if check {
        cfg!(target_os = "macos") && priority == Priority::Background
    } else {
        lower_priority(priority)
    };
    let opts = PoolOptions {
        out: out.unwrap_or_else(|| PathBuf::from("out/design").join(&d.name)),
        threads: use_threads(threads),
        background,
        max_wall_seconds: (max_minutes > 0.0).then_some(max_minutes * 60.0),
    };
    let start = d.start(&spec);
    let names: Vec<String> = d.vary.iter().map(|v| knob(v.what).to_string()).collect();
    let at = |values: &[f64]| -> String {
        names
            .iter()
            .zip(values)
            .map(|(n, v)| format!("{n} {v:.3}"))
            .collect::<Vec<_>>()
            .join(", ")
    };
    let (lo, hi) = d.aim.peel_speed_ms;
    println!(
        "design {} of {}: a peel of {lo} to {hi} m/s along {} m of the break, the wave at least \
         {} m high where it breaks, its energy weighted {}",
        d.name, spec.name, d.aim.length_m, d.aim.height_m, d.aim.energy_weight
    );
    println!("it starts from {}", at(&start));
    let first = d.pool_at(&spec, &start);
    let mut each = first.clone();
    each.frame_interval_s = d.frame_interval_s;
    let estimate = estimate_pool(&each, &opts);
    println!(
        "up to {} runs of at most about {} each on {} thread(s){}: {} in all (a rough guess)",
        d.max_runs,
        human(estimate),
        opts.threads,
        if opts.background {
            " on the efficiency cores"
        } else {
            ""
        },
        human(estimate * d.max_runs as f64)
    );
    if check {
        return first.check();
    }
    let run = |spec: &PoolSpec, o: &PoolOptions| run_pool(spec, o, |_, _| {}).map(|s| s.report);
    let found = design(&d, &spec, &opts, run, |t| {
        let detail = match &t.score {
            Some(s) => format!(
                "score {:.4}: peel {:.3}, height {:.3}, length {:.3}, energy {:.3}; median peel \
                 {}, {:.0} m that meets the aim, in {}",
                s.total,
                s.peel,
                s.height,
                s.length,
                s.energy,
                s.median_peel_ms
                    .map_or("none".into(), |v| format!("{v:.1} m/s")),
                s.stretch_m,
                human(t.wall_seconds)
            ),
            None => t.outcome.clone(),
        };
        println!("  {:2}  {}  {detail}", t.n, at(&t.values));
    })?;
    println!(
        "{} runs in {}; {}",
        found.runs,
        human(found.wall_seconds),
        match &found.stopped {
            None => "the simplex closed in on its best".to_string(),
            Some(why) => format!("stopped: {why}"),
        }
    );
    match (found.best, &found.best_pool) {
        (Some(b), Some(path)) => {
            let t = &found.tried[b];
            println!("best: {}, score {:.4}", at(&t.values), t.total);
            println!(
                "wrote {} and {}; run the best with `wavesim pool {}`, and cut its tube with \
                 `wavesim slice --pool`",
                opts.out.join("design.json").display(),
                path.display(),
                path.display()
            );
        }
        _ => println!("no version of the pool could be run"),
    }
    Ok(())
}

fn pool_measure(
    run: &std::path::Path,
    pool: Option<&std::path::Path>,
    out: Option<PathBuf>,
    steep_deg: f64,
) -> Result<(), Error> {
    if !(steep_deg > 0.0 && steep_deg < 90.0) {
        return Err(Error::Setup(format!(
            "--steep-deg {steep_deg}: a slope between 0 and 90 degrees"
        )));
    }
    let spec = match pool {
        Some(file) => PoolSpec::read(file)?,
        None => run_pool_spec(&waveio::RunHeader::read(run)?).ok_or_else(|| {
            Error::Setup(format!(
                "{}: its header keeps no pool; name the pool's file with --pool",
                run.display()
            ))
        })?,
    };
    let report = measure(run, &spec, steep_deg.to_radians().tan())?;
    let points: Vec<_> = report.metrics.break_line.iter().flatten().collect();
    let mut speeds: Vec<f64> = points
        .iter()
        .filter_map(|p| p.peel_speed_ms.map(f64::abs))
        .collect();
    speeds.sort_by(f64::total_cmp);
    println!(
        "{}: at a front of {steep_deg} degrees it breaks on {} of {} rows{}",
        run.display(),
        points.len(),
        report.metrics.break_line.len(),
        speeds
            .get(speeds.len() / 2)
            .map_or(String::new(), |v| format!(
                ", peeling at {v:.2} m/s (median)"
            ))
    );
    for ride in &report.metrics.rides {
        println!(
            "  a ride of {:.0} m in {:.1} s on a wave {:.2} m high",
            ride.length_m, ride.duration_s, ride.height_m
        );
    }
    let out = out.unwrap_or_else(|| run.join("measured.json"));
    let json = |source| waveio::Error::Json {
        path: out.clone(),
        source,
    };
    // The report, and the slope it was measured at.
    let mut kept = serde_json::to_value(&report).map_err(json)?;
    kept["steep_deg"] = serde_json::json!(steep_deg);
    let text = serde_json::to_string_pretty(&kept).map_err(json)?;
    std::fs::write(&out, text + "\n")
        .map_err(|e| Error::Setup(format!("{}: {e}", out.display())))?;
    println!("wrote {}", out.display());
    Ok(())
}

/// How a number a design varies is written in its file.
fn knob(k: Knob) -> &'static str {
    match k {
        Knob::ReefAngleDeg => "reef_angle_deg",
        Knob::ReefXM => "reef_x_m",
        Knob::RampRun => "ramp_run",
        Knob::ShelfM => "shelf_m",
        Knob::WaveHeightM => "wave_height_m",
        Knob::ModuleDelayS => "module_delay_s",
        Knob::ModuleTaper => "module_taper",
    }
}

fn pool(spec: &PoolSpec, opts: &PoolOptions) -> Result<(), Error> {
    let mut last = -1;
    let s = run_pool(spec, opts, |time, frames| {
        let tens = (time / 10.0) as i32;
        if tens != last {
            last = tens;
            eprintln!("  t = {time:5.1} s  ({frames} frames)");
        }
    })?;
    println!(
        "{:.0} simulated seconds, {} steps in {}; {} frames",
        s.seconds,
        s.steps,
        human(s.wall_seconds),
        s.frames
    );
    let r = &s.report;
    let broken = r.metrics.break_line.iter().flatten().count();
    println!(
        "it breaks on {broken} of {} rows{}",
        r.metrics.break_line.len(),
        if spec.mirrored {
            " (all numbers are of this half)"
        } else {
            ""
        }
    );
    for ride in &r.metrics.rides {
        println!(
            "  a ride of {:.0} m in {:.1} s ({:.1} m/s) from ({:.0}, {:.0}) to ({:.0}, {:.0}) m, on a \
             wave {:.2} m high",
            ride.length_m,
            ride.duration_s,
            ride.length_m / ride.duration_s,
            ride.from_m.0,
            ride.from_m.1,
            ride.to_m.0,
            ride.to_m.1,
            ride.height_m
        );
    }
    println!(
        "{} long enough for a surfer of its own ({} m)",
        r.metrics.riders, r.settings.min_ride_m
    );
    if let Some(e) = r.energy_j {
        println!("the wave holds {:.2} kWh", e / 3.6e6);
    }
    match (r.reset_s, r.waves_per_hour) {
        (Some(reset), Some(rate)) => {
            println!("calm again {reset:.0} s after it broke: {rate:.0} waves an hour");
        }
        _ => println!("the pool was not calm again by the end"),
    }
    if s.truncated {
        println!("stopped at its time limit: a shorter run, but a complete one");
    }
    println!("wrote {}", s.header.display());
    Ok(())
}

/// Mead & Black's (2001) breaking intensity for a vortex ratio. Their classes stop at 3.1, and
/// leave gaps of 0.01 between them, which go to the heavier class here.
fn intensity(ratio: f64) -> &'static str {
    match ratio {
        r if r < 1.6 => "rounder than Mead & Black's extreme class",
        r if r <= 1.9 => "extreme",
        r if r <= 2.2 => "very high",
        r if r <= 2.5 => "high",
        r if r <= 2.8 => "medium to high",
        r if r <= 3.1 => "medium",
        _ => "longer than Mead & Black's medium class",
    }
}

fn tubes(slices: &[PathBuf]) -> Result<(), Error> {
    for dir in slices {
        let s = waveio::Slice::read(dir)?;
        let name = dir.display();
        match wavesim::slice::landed_tube(&s)? {
            None => println!("{name}: no tube (ended: {})", s.header.ended),
            Some(t) => println!(
                "{name}: {:.2} m tall x {:.2} m wide, {:.2} m^2 of air; ellipse {:.2} x {:.2} m \
                 at {:.0} deg; vortex ratio {:.2} ({})",
                t.height,
                t.width,
                t.area,
                t.length,
                t.breadth,
                t.tilt,
                t.vortex_ratio(),
                intensity(t.vortex_ratio())
            ),
        }
        if let Some(lip) = wavesim::slice::landed_lip(&s)? {
            // Against the crest's height when the face stood vertical, where the slice has it.
            let height = s.header.curl.map(|c| c.crest);
            let share = |m: f64| height.map_or(String::new(), |h| format!(" ({:.2} H)", m / h));
            println!(
                "{name}: lip {:.2} m thick over the tube's roof{}, {:.2} m across halfway down its \
                 front{}",
                lip.roof,
                share(lip.roof),
                lip.curtain,
                share(lip.curtain)
            );
        }
    }
    Ok(())
}

/// The tallest break of each stretch of coast in the middle half of the width (the sides are a
/// margin, see `side_margin_cells`).
fn breaks(dir: &std::path::Path, stretch: f64) -> Result<(), Error> {
    let points = wavesim::update_breaks(dir)?;
    // The header alone: update_breaks has just read the frames, and they can be 560 MB.
    let header = waveio::RunHeader::read(dir)?;
    let (ny, dy) = (header.ny, header.dy);
    let margin = header
        .waves
        .get("side_margin_cells")
        .and_then(|v| v.as_u64())
        .unwrap_or(0) as usize;
    let rows = (stretch / dy).round().max(1.0) as usize;
    println!(
        "along the shore    breaks at x     depth   height   slope    surf similarity      reflection"
    );
    for first in (margin..ny - margin).step_by(rows) {
        let last = (first + rows).min(ny - margin);
        let Some(p) = points[first..last]
            .iter()
            .flatten()
            .max_by(|a, b| a.height_m.total_cmp(&b.height_m))
        else {
            println!(
                "  y {:4.0}-{:4.0} m   no break",
                first as f64 * dy,
                last as f64 * dy
            );
            continue;
        };
        let breaker = format!("{:.2} {:?}", p.surf_similarity, p.breaker);
        let reflection = p.reflection.map_or("-".into(), |r| format!("{r:.2}"));
        println!(
            "  y {:4.0}-{:4.0} m   {:7.0} m   {:5.1} m   {:4.1} m   1:{:<4.0}   {breaker:<19}  {reflection:>4}{}",
            first as f64 * dy,
            last as f64 * dy,
            p.x_m,
            p.depth_m,
            p.height_m,
            1.0 / p.slope.max(1e-6),
            if p.shore_break {
                "   onto the shore"
            } else {
                ""
            }
        );
    }
    println!("updated {}", dir.join("run.json").display());
    Ok(())
}

fn info(path: &std::path::Path) -> Result<(), Error> {
    let bed = waveio::Bed::read(path)?;
    let h = &bed.header;
    let (lo, hi) = bed
        .elevation
        .iter()
        .fold((f32::INFINITY, f32::NEG_INFINITY), |(a, b), &v| {
            (a.min(v), b.max(v))
        });
    let wet =
        bed.elevation.iter().filter(|&&v| v < 0.0).count() as f64 / bed.elevation.len() as f64;
    println!("{} ({})", h.name, h.description);
    println!(
        "{} x {} cells of {} x {} m = {:.0} x {:.0} m",
        h.nx,
        h.ny,
        h.dx,
        h.dy,
        h.nx as f64 * h.dx,
        h.ny as f64 * h.dy
    );
    println!(
        "elevation {lo:.1} .. {hi:.1} m; {:.0}% below mean sea level",
        100.0 * wet
    );
    println!(
        "+x points along compass bearing {:.0} deg (the direction waves travel)",
        h.frame.x_bearing_deg
    );
    if let Some(name) = h.source.get("name").and_then(|v| v.as_str()) {
        println!("source: {name}");
    }
    Ok(())
}

#[cfg(all(test, target_os = "macos"))]
mod tests {
    use std::os::unix::process::ExitStatusExt;
    use std::process::ExitStatus;

    use super::*;

    #[test]
    fn taskpolicy_is_where_the_run_looks_for_it() {
        assert!(std::path::Path::new(TASKPOLICY).exists());
    }

    #[test]
    fn a_taskpolicy_that_fails_or_is_missing_is_reported() {
        assert_eq!(moved(Ok(ExitStatus::from_raw(0))), Ok(()));
        let failed = moved(Ok(ExitStatus::from_raw(1 << 8))).unwrap_err();
        assert!(failed.contains("failed"), "{failed}");
        let missing = moved(Err(std::io::Error::from(std::io::ErrorKind::NotFound))).unwrap_err();
        assert!(missing.contains("could not start"), "{missing}");
    }
}
