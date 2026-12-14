//! One grid being run: stepping it, watching its time step, its frames and its statistics, and how
//! long it will take. What drives it, and what else is worth recording, is the caller's.

use std::path::PathBuf;

use wavecore::{G, Solver, State, THREADED_CELLS};
use waveio::{Bed, RunWriter};

use crate::{Error, setup};

/// One grid being run: its solver, its water, and the run directory it writes frames to.
pub(crate) struct Stage {
    pub(crate) bed: Bed,
    pub(crate) solver: Solver,
    pub(crate) state: State,
    pub(crate) writer: RunWriter,
    pub(crate) tide: f64,
    pub(crate) frame_interval: f64,
    pub(crate) next_frame: f64,
    pub(crate) frames: usize,
    pub(crate) steps: u64,
    pub(crate) max_rise: f64,
    pub(crate) eta: Vec<f32>,
    pub(crate) breaking: Vec<f32>,
    pub(crate) stats: Stats,
    /// Where the grid starts in the bed file's frame, along x, metres.
    pub(crate) x0: f64,
    watch: StepWatch,
}

/// A run's time step averaged over this many steps is checked for a collapse.
const WATCH_STEPS: u32 = 1000;

/// A run whose time step, averaged over [`WATCH_STEPS`], is this many times shorter than the
/// still sea's has gone wrong. The step is set by the fastest water, `|u| + c` along each
/// axis, and in still water by the deepest cell: at Coxos about 20 m/s on the coarse grid.
/// Surf and swash stay below that, so a fifth of the step means water near 100 m/s, as when a
/// sponge on land once sped films microns deep up to tens of m/s on Pipeline and cut the step
/// eightfold; the run then crawls to its time limit and looks merely unfinished.
const COLLAPSE: f64 = 5.0;

/// Watches the time step for a collapse, [`WATCH_STEPS`] steps at a time.
struct StepWatch {
    /// The still sea's step; 0 if it has none (no water), which turns the watch off.
    reference: f64,
    steps: u32,
    seconds: f64,
}

impl StepWatch {
    fn new(reference: f64) -> Self {
        Self {
            reference: if reference.is_finite() {
                reference
            } else {
                0.0
            },
            steps: 0,
            seconds: 0.0,
        }
    }

    /// Count a step of `stable` seconds (the stable step, before it is shortened to land on a
    /// frame). At the end of each block of steps, `Some(ratio)` if their average was more than
    /// [`COLLAPSE`] times shorter than the still sea's.
    fn collapsed(&mut self, stable: f64) -> Option<f64> {
        self.steps += 1;
        self.seconds += stable;
        if self.steps < WATCH_STEPS {
            return None;
        }
        let mean = self.seconds / f64::from(self.steps);
        (self.steps, self.seconds) = (0, 0.0);
        (mean * COLLAPSE < self.reference).then(|| self.reference / mean)
    }
}

/// What a grid records at every step from `from` on, rather than in frames, which are too far
/// apart to catch a crest: how long each cell spent breaking, and the highest and lowest the
/// surface got there.
pub(crate) struct Stats {
    pub(crate) from: f64,
    pub(crate) seconds: f64,
    pub(crate) breaking_seconds: Vec<f64>,
    eta_max: Vec<f64>,
    eta_min: Vec<f64>,
    /// The surface in each cell at the latest step recorded.
    pub(crate) eta: Vec<f64>,
    now: Vec<f64>,
    phi: Vec<f64>,
}

/// When a grid starts, when its statistics do, and how often it writes a frame, in seconds.
#[derive(Clone, Copy)]
pub(crate) struct Times {
    pub(crate) start: f64,
    pub(crate) stats_from: f64,
    pub(crate) frame_interval: f64,
}

/// A cell reads as breaking where the breaking field is at least this.
pub const BREAKING: f64 = 0.8;

/// Single precision, as the files keep it.
pub(crate) fn f32s(v: &[f64]) -> Vec<f32> {
    v.iter().map(|&x| x as f32).collect()
}

impl Stage {
    pub(crate) fn new(
        bed: Bed,
        solver: Solver,
        out: &std::path::Path,
        settings: serde_json::Value,
        tide: f64,
        times: Times,
    ) -> Result<Self, Error> {
        let Times {
            start,
            stats_from,
            frame_interval,
        } = times;
        let grid = bed.grid();
        let mut state = State::lake_at_rest(&grid, &solver.bed, 0.0);
        state.time = start;
        let x0 = settings["cropped_offshore_m"].as_f64().unwrap_or(0.0);
        let watch = StepWatch::new(solver.stable_dt(&state));
        let writer = RunWriter::create(out, &bed, &["eta", "breaking"], settings)?;
        let cells = grid.nx * grid.ny;
        Ok(Self {
            bed,
            solver,
            state,
            writer,
            tide,
            frame_interval,
            next_frame: (start / frame_interval - 1e-9).ceil() * frame_interval,
            frames: 0,
            steps: 0,
            max_rise: 0.0,
            eta: vec![0.0; cells],
            breaking: vec![0.0; cells],
            stats: Stats {
                from: stats_from.max(start),
                seconds: 0.0,
                breaking_seconds: vec![0.0; cells],
                eta_max: vec![f64::NEG_INFINITY; cells],
                eta_min: vec![f64::INFINITY; cells],
                eta: vec![0.0; cells],
                now: vec![0.0; cells],
                phi: Vec::new(),
            },
            x0,
            watch,
        })
    }

    /// The fraction of the recorded time each cell spent breaking.
    pub(crate) fn breaking_fraction(&self) -> Vec<f64> {
        let t = self.stats.seconds.max(f64::MIN_POSITIVE);
        self.stats.breaking_seconds.iter().map(|s| s / t).collect()
    }

    pub(crate) fn time(&self) -> f64 {
        self.state.time
    }

    /// Write a frame if one is due; the breaking field is returned for a look at it.
    pub(crate) fn frame_if_due(&mut self) -> Result<bool, Error> {
        if self.state.time < self.next_frame - 1e-9 {
            return Ok(false);
        }
        let grid = self.bed.grid();
        let mut rise = 0.0_f64;
        for (n, (i, j)) in grid.interior().enumerate() {
            let k = grid.idx(i, j);
            self.eta[n] = (self.state.h[k] + f64::from(self.bed.elevation[n])) as f32;
            if self.state.h[k] > 1e-3 {
                rise = rise.max(f64::from(self.eta[n]) - self.tide);
            }
        }
        if !rise.is_finite() || rise > 100.0 || self.eta.iter().any(|v| !v.is_finite()) {
            return Err(Error::Unstable {
                time: self.state.time,
                what: format!("surface {rise:.1} m above still water"),
            });
        }
        self.max_rise = self.max_rise.max(rise);
        for (b, v) in self
            .breaking
            .iter_mut()
            .zip(self.solver.breaking_indicator(&self.state))
        {
            *b = v as f32;
        }
        self.writer
            .write_frame(self.state.time, &[&self.eta, &self.breaking])?;
        self.frames += 1;
        self.next_frame += self.frame_interval;
        Ok(true)
    }

    /// The next step: as long as is stable, ending no later than `until` or the next frame.
    /// Water that is no longer a number, or moves infinitely fast, or a step that has
    /// collapsed (see [`COLLAPSE`]), is an [`Error::Unstable`] that says where.
    pub(crate) fn next_dt(&mut self, until: f64) -> Result<f64, Error> {
        let stable = self.solver.stable_dt(&self.state);
        if stable.is_nan() || stable <= 0.0 {
            return Err(self.unstable("the water is no longer a number or moves infinitely fast"));
        }
        if stable.is_infinite() {
            return Err(setup("no water in the domain at this tide"));
        }
        if let Some(ratio) = self.watch.collapsed(stable) {
            return Err(self.unstable(&format!(
                "the time step fell to 1/{ratio:.0} of the still sea's over the last \
                 {WATCH_STEPS} steps"
            )));
        }
        Ok(stable
            .min(self.next_frame - self.state.time)
            .min(until - self.state.time))
    }

    /// A blow-up, `why`, at the cell that limits the step now, in the bed file's frame.
    fn unstable(&self, why: &str) -> Error {
        let g = self.bed.grid();
        let at = match self.solver.limiting_cell(&self.state) {
            Some(c) => format!(
                "; at x = {:.0} m, y = {:.0} m the water is {:.3} m deep and moving at {:.1} m/s",
                self.x0 + (c.i as f64 + 0.5) * g.dx,
                (c.j as f64 + 0.5) * g.dy,
                c.depth,
                c.speed
            ),
            None => String::new(),
        };
        Error::Unstable {
            time: self.state.time,
            what: format!("{why}{at}"),
        }
    }

    pub(crate) fn advance(&mut self, dt: f64) {
        self.solver.step(&mut self.state, dt);
        self.steps += 1;
    }

    /// Record the statistics for a step of `dt` that has just ended (for a grid driven by
    /// another, after it has been pulled towards that one). Returns how much of the step they
    /// cover: none of it before they start. A caller that records more of its own takes the
    /// surface from `stats.eta`.
    pub(crate) fn record(&mut self, dt: f64) -> f64 {
        let st = &mut self.stats;
        let inside = dt.min(self.state.time - st.from);
        if inside <= 0.0 {
            return 0.0;
        }
        self.solver
            .breaking_into(&mut self.state, &mut st.phi, &mut st.now);
        let grid = self.bed.grid();
        for (n, (i, j)) in grid.interior().enumerate() {
            let eta = self.state.h[grid.idx(i, j)] + f64::from(self.bed.elevation[n]);
            st.eta[n] = eta;
            st.eta_max[n] = st.eta_max[n].max(eta);
            st.eta_min[n] = st.eta_min[n].min(eta);
            if st.now[n] >= BREAKING {
                st.breaking_seconds[n] += inside;
            }
        }
        st.seconds += inside;
        inside
    }

    /// One step of [`Stage::next_dt`], recorded; returns what [`Stage::record`] does.
    pub(crate) fn step(&mut self, until: f64) -> Result<f64, Error> {
        let dt = self.next_dt(until)?;
        self.advance(dt);
        Ok(self.record(dt))
    }

    /// Write the statistics, with any `extra` fields recorded over the same time, the `notes`
    /// and the header. Returns the header's path.
    pub(crate) fn finish(
        mut self,
        truncated: bool,
        notes: &[(&str, serde_json::Value)],
        extra: &[(&str, Vec<f32>)],
    ) -> Result<PathBuf, Error> {
        if truncated {
            self.writer.note("truncated", serde_json::json!(true));
            self.writer
                .note("stopped_at_s", serde_json::json!(self.state.time));
        }
        for (key, value) in notes {
            self.writer.note(key, value.clone());
        }
        if self.stats.seconds > 0.0 {
            let fraction = f32s(&self.breaking_fraction());
            let (high, low) = (f32s(&self.stats.eta_max), f32s(&self.stats.eta_min));
            let (mut names, mut blocks) = (
                vec!["break_fraction", "eta_max", "eta_min"],
                vec![&fraction[..], &high, &low],
            );
            for (name, values) in extra {
                names.push(name);
                blocks.push(values);
            }
            self.writer
                .write_stats(&names, &blocks, self.stats.from, self.state.time)?;
        }
        Ok(self.writer.finish()?)
    }
}

/// A rough guess of the wall-clock seconds one grid takes for `seconds` simulated seconds at still
/// water `tide`, at a cost per cell and step calibrated on one Apple M5. It counts every cell the
/// solver stores, ghost layers included, which on a thin grid are most of them, and its steps at
/// the time step of its deepest water. A grid too small to share out runs on one thread. On the
/// efficiency cores (`background`) it takes 3.5 times as long.
pub(crate) fn wall_seconds(
    bed: &Bed,
    tide: f64,
    seconds: f64,
    dispersive: bool,
    threads: usize,
    background: bool,
) -> f64 {
    let one_thread = if dispersive { 715e-9 } else { 357e-9 };
    let cores = if background { 3.5 } else { 1.0 };
    let grid = bed.grid();
    let deepest = bed
        .elevation
        .iter()
        .fold(f64::INFINITY, |m, &z| m.min(f64::from(z)));
    let c = (G * (tide - deepest).max(1.0)).sqrt();
    let dt = 0.4 / (c / grid.dx + c / grid.dy);
    let speedup = if grid.cells() >= THREADED_CELLS {
        (threads.clamp(1, 6) as f64).powf(0.8)
    } else {
        1.0
    };
    grid.cells() as f64 * seconds / dt * one_thread / speedup * cores
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_step_a_fifth_of_the_still_seas_or_less_for_a_whole_block_is_a_collapse() {
        let mut w = StepWatch::new(0.1);
        // Surf and swash at 70% of the still sea's step: fine, block after block.
        for _ in 0..3 * WATCH_STEPS {
            assert_eq!(w.collapsed(0.07), None);
        }
        // A tenth of it, the whole block: a collapse, reported at the block's end.
        for _ in 0..WATCH_STEPS - 1 {
            assert_eq!(w.collapsed(0.01), None);
        }
        let ratio = w.collapsed(0.01).unwrap();
        assert!((ratio - 10.0).abs() < 1e-9, "{ratio}");
        // A burst of tiny steps inside an otherwise ordinary block is not.
        for k in 0..WATCH_STEPS {
            let dt = if k < 100 { 0.001 } else { 0.1 };
            assert_eq!(w.collapsed(dt), None);
        }
        // With no still sea to compare with, the watch is off.
        let mut off = StepWatch::new(f64::INFINITY);
        for _ in 0..WATCH_STEPS {
            assert_eq!(off.collapsed(1e-9), None);
        }
    }

    #[test]
    fn water_that_is_no_longer_a_number_is_a_blow_up_at_its_cell_not_a_dry_domain() {
        let dir = std::env::temp_dir().join(format!("wavesim-unit-nan-{}", std::process::id()));
        let bed = Bed {
            header: Bed::header_for("flat", 20, 10, 2.0, 2.0),
            elevation: vec![-3.0; 200],
        };
        let solver = Solver::new(bed.grid(), bed.bathymetry(0.0));
        let settings = serde_json::json!({"cropped_offshore_m": 100.0});
        let times = Times {
            start: 0.0,
            stats_from: 1e9,
            frame_interval: 5.0,
        };
        let mut stage = Stage::new(bed, solver, &dir, settings, 0.0, times).unwrap();
        stage.step(60.0).unwrap();

        let g = stage.bed.grid();
        stage.state.hu[g.idx(wavecore::GHOST + 7, wavecore::GHOST + 3)] = f64::NAN;
        let err = stage.step(60.0).unwrap_err();
        assert!(matches!(err, Error::Unstable { .. }), "{err}");
        // Cell (7, 3) of a grid that starts 100 m into the bed file, on 2 m cells.
        assert!(err.to_string().contains("x = 115 m, y = 7 m"), "{err}");

        stage.state.h.fill(f64::NAN);
        let err = stage.step(60.0).unwrap_err();
        assert!(matches!(err, Error::Unstable { .. }), "{err}");
        let _ = std::fs::remove_dir_all(&dir);
    }
}
