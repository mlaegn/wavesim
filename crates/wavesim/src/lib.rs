//! Run a monochromatic swell over a bed file and write frames.
//!
//! The swell travels along +x of the bed's frame (towards the beach), so the direction
//! is chosen when the bed is fetched. The wave-maker makes a sinusoid, so it goes in the
//! shallowest water where a sinusoid is still the right wave (see [`MAX_SECOND_HARMONIC`]);
//! a sponge behind it absorbs the seaward-going half, and the bed further offshore than the
//! sponge needs is cropped off. The sides are walls: for a swell travelling along +x a wall is
//! a mirror, so it leaves the incoming swell untouched.

pub mod front;
pub mod handoff;
pub mod pool;
pub mod slice;

use std::path::PathBuf;
use std::time::Instant;

pub use front::Fronts;
use wavecore::{
    Dispersion, DispersionStats, EddyViscosity, G, GHOST, Order, Relaxation, Solver, Sponge, State,
    THREADED_CELLS, WaveMaker, linear_wave,
};
pub use waveio::Bed;
use waveio::RunWriter;

#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error(transparent)]
    Io(#[from] waveio::Error),
    #[error("{0}")]
    Setup(String),
    #[error("the solution blew up at t = {time:.1} s ({what})")]
    Unstable { time: f64, what: String },
    #[error(
        "this run would take about {} on {threads} thread(s){}, more than its budget of {}; \
         allow it with a larger --max-minutes, or make it smaller (a coarser bed with \
         tools/fetch_spot.py --cell 6, or a shorter --duration)",
        human(*.estimate), if *.background { " on the efficiency cores" } else { "" }, human(*.budget)
    )]
    OverBudget {
        estimate: f64,
        budget: f64,
        threads: usize,
        background: bool,
    },
}

/// "45 seconds", "3.5 minutes".
pub fn human(seconds: f64) -> String {
    if seconds < 90.0 {
        format!("{seconds:.0} seconds")
    } else {
        format!("{:.1} minutes", seconds / 60.0)
    }
}

#[derive(Clone, Debug)]
pub struct RunOptions {
    /// Path of the bed file's JSON header.
    pub bed: PathBuf,
    /// Output directory.
    pub out: PathBuf,
    /// Wave height (trough to crest) in metres at the wave-maker.
    pub height: f64,
    /// Wave period in seconds.
    pub period: f64,
    /// Still-water level in metres above mean sea level.
    pub tide: f64,
    /// Simulated seconds; `None` plans it (see [`Plan::duration`]).
    pub duration: Option<f64>,
    /// Seconds between output frames.
    pub frame_interval: f64,
    /// Manning roughness in s/m^(1/3); zero switches friction off.
    pub manning: f64,
    /// Use the dispersive (Serre-Green-Naghdi) equations with the fifth-order scheme.
    /// `false` runs plain shallow water with the MC limiter, in which tall waves steepen
    /// into shocks wherever they are.
    pub dispersive: bool,
    /// Follow breaking fronts and give them an eddy viscosity (`wavecore::Breaking::viscosity`),
    /// so broken waves lose height on their way to the shore as the laboratory's do. Only with
    /// `dispersive`. Off by default: it breaks a plunging laboratory wave early, and has not
    /// been tried on a reef (docs/ocean/surf-zone.md).
    pub breaking_viscosity: bool,
    /// Plain shallow water shoreward of this break line, the rest dispersive as usual
    /// ([`Solver::with_shallow_cells`]), so broken waves dissipate as shocks instead of going
    /// on as smooth bores. The line comes from an earlier run of the same bed and swell without
    /// it ([`BreakLine::from_run`]), so the break itself cannot move. Only with `dispersive`,
    /// and not with `breaking_viscosity` or a hand-off. Experimental (docs/ocean/surf-zone.md).
    pub shallow_inside: Option<BreakLine>,
    /// Run the swell's crossing on cells twice as large and only the reef on the bed's own
    /// cells, driven by the coarse run (see [`Fine`]); `false` runs everything on one grid.
    pub nested: bool,
    /// Threads the solver runs on; only used to estimate how long the run takes.
    pub threads: usize,
    /// The run is on macOS's efficiency cores (background priority), which are cool but about
    /// 3.5 times slower; only used to estimate how long the run takes.
    pub background: bool,
    /// Refuse to start a run estimated to take longer than this many seconds of wall-clock time
    /// ([`estimate_seconds`]). `None` starts anything.
    pub budget_seconds: Option<f64>,
    /// Stop after this many seconds of wall-clock time and keep what has been simulated, as a
    /// valid run marked `truncated`. `None` runs to the end. With [`RunOptions::budget_seconds`]
    /// it is the guard that keeps a run from using a laptop for longer than intended: the
    /// budget refuses what is seen coming, this stops what was not.
    pub max_wall_seconds: Option<f64>,
    /// Save lines of the sea, each when the first crest of the settled sea passes a point on
    /// it, for `wavesim slice` to break that wave with its full shape.
    pub handoff: Vec<HandoffLine>,
}

/// Where a run saves a wave for the slice solver: the line `y` metres along the shore, at the
/// last point of it, coming from offshore, after which the water stays shallower than `depth`.
#[derive(Clone, Copy, Debug)]
pub struct HandoffLine {
    pub y: f64,
    pub depth: f64,
}

/// Where an earlier run broke: each row's break point, the tallest wave before the shore
/// (`break_line` in its `run.json`), as `(y, x)` in metres in the bed file's frame, in order
/// of `y`. Rows where it found none are left out.
#[derive(Clone, Debug, PartialEq)]
pub struct BreakLine {
    pub points: Vec<(f64, f64)>,
    /// The earlier run's row spacing: a row of another grid takes the nearest point within
    /// one and a half of these, and has no break point otherwise.
    pub spacing: f64,
    /// The run it came from, for the record.
    pub from: PathBuf,
}

impl BreakLine {
    /// The break line of the run in `dir`, which must have had the same swell and tide as
    /// `opts` and neither the breaking viscosity (its tallest point can jump to a reflection
    /// offshore) nor a break line of its own.
    pub fn from_run(dir: &std::path::Path, opts: &RunOptions) -> Result<Self, Error> {
        let header = waveio::RunHeader::read(dir)?;
        let w = &header.waves;
        let number = |key: &str| w.get(key).and_then(serde_json::Value::as_f64);
        let wrong = |what: String| {
            setup(format!(
                "the break line in {} cannot be used: {what}",
                dir.display()
            ))
        };
        for (key, want) in [
            ("wave_height_m", opts.height),
            ("wave_period_s", opts.period),
            ("tide_m", opts.tide),
        ] {
            match number(key) {
                Some(v) if (v - want).abs() < 1e-9 => {}
                v => return Err(wrong(format!("its {key} is {v:?}, this run's is {want}"))),
            }
        }
        let flag = |key: &str| w.get(key).and_then(serde_json::Value::as_bool) == Some(true);
        if flag("breaking_viscosity") {
            return Err(wrong("it ran with the breaking viscosity".into()));
        }
        if w.get("shallow_inside_from").is_some_and(|v| !v.is_null()) {
            return Err(wrong("it ran with a break line of its own".into()));
        }
        let x0 =
            number("cropped_offshore_m").ok_or_else(|| wrong("no cropped_offshore_m".into()))?;
        let rows = w
            .get("break_line")
            .and_then(serde_json::Value::as_array)
            .ok_or_else(|| wrong("it has no break_line".into()))?;
        let points: Vec<(f64, f64)> = rows
            .iter()
            .enumerate()
            .filter_map(|(j, p)| {
                let x = p.get("x_m")?.as_f64()?;
                Some(((j as f64 + 0.5) * header.dy, x0 + x))
            })
            .collect();
        if points.is_empty() {
            return Err(wrong("no row of it broke".into()));
        }
        Ok(Self {
            points,
            spacing: header.dy,
            from: dir.to_path_buf(),
        })
    }

    /// The break point's `x` for the row at `y`, if the line has one within reach.
    fn x_at(&self, y: f64) -> Option<f64> {
        let k = self.points.partition_point(|&(py, _)| py < y);
        [k.checked_sub(1), Some(k)]
            .into_iter()
            .flatten()
            .filter_map(|k| self.points.get(k))
            .min_by(|a, b| (a.0 - y).abs().total_cmp(&(b.0 - y).abs()))
            .filter(|p| (p.0 - y).abs() <= 1.5 * self.spacing)
            .map(|p| p.1)
    }

    /// For each interior cell of a grid whose first column starts `x0` metres into the bed
    /// file: is it at or shoreward of its row's break point.
    fn shoreward(&self, grid: &wavecore::Grid, x0: f64) -> Vec<bool> {
        let mut cells = Vec::with_capacity(grid.nx * grid.ny);
        for j in 0..grid.ny {
            let xb = self.x_at((j as f64 + 0.5) * grid.dy);
            for i in 0..grid.nx {
                let x = x0 + (i as f64 + 0.5) * grid.dx;
                cells.push(xb.is_some_and(|xb| x >= xb - 1e-6));
            }
        }
        cells
    }
}

/// Watches one line of a grid, once the sea has settled, for the first crest to pass the
/// hand-off point, and keeps the line at that moment for `handoff_y<y>.json` in the run: the
/// surface above still water and the velocity along the line, `hu / h`, at every cell, in the
/// bed file's frame. The velocity across the line is left out; a slice is two-dimensional. The
/// file is written when the run ends, with where the settled sea broke seaward of the point, if
/// it did (see [`Catch::finish`]), and the swell and tide it came from: its surface and bed are
/// relative to still water at that tide, and a slice must put it over the same water.
struct Catch {
    line: HandoffLine,
    /// The run's still-water level above mean sea level, and its swell's height (crest to
    /// trough at the wave-maker).
    tide: f64,
    height: f64,
    path: PathBuf,
    /// The grid's `x = 0` in the bed file's frame.
    offset: f64,
    row: usize,
    at: usize,
    history: [f64; 3],
    /// The swell's period, and the highest the surface has been at the hand-off point since a
    /// period before the sea settled: a crest counts only if it is at least
    /// [`CREST_SHARE`] of that, so a small ripple between waves is not taken for one.
    period: f64,
    highest: f64,
    /// The line, once saved.
    doc: Option<serde_json::Value>,
}

/// How high, relative to the highest crest at the hand-off point over the last period or more,
/// a crest must be for a run to save the line as it passes. A 3.5 m, 16 s swell on Pipeline
/// sent a ripple 6 cm high past the point first, which a bare rise-and-fall above still water
/// took for the wave.
const CREST_SHARE: f64 = 0.8;

/// The row of `bed` that `line` runs along, and the column of its hand-off point there: the last
/// one, coming from offshore, after which the water stays shallower than `line.depth` at `tide`.
/// `None` if there is none inside the grid.
fn handoff_point(bed: &Bed, tide: f64, line: HandoffLine) -> Option<(usize, usize)> {
    let g = bed.grid();
    let b = bed.bathymetry(tide);
    let row = ((line.y / g.dy).floor().max(0.0) as usize).min(g.ny - 1);
    let depth = |i: usize| -b.b[g.idx(GHOST + i, GHOST + row)];
    let wet = (0..g.nx).take_while(|&i| depth(i) > 0.0).count();
    let mut at = wet.saturating_sub(1);
    while at > 0 && depth(at - 1) < line.depth {
        at -= 1;
    }
    (at > 0 && depth(at) < line.depth).then_some((row, at))
}

/// How much of the line behind a hand-off point `depth` deep a slice needs: back to the trough
/// behind the wave, half a wavelength, and its taper, 0.15 of one, and 10 m more, with a margin
/// for a crest that has passed the point.
fn handoff_reach(period: f64, depth: f64) -> f64 {
    let wavelength = std::f64::consts::TAU
        / wavecore::linear_wave(std::f64::consts::TAU / period, depth, true).k;
    0.75 * wavelength + 10.0
}

impl Catch {
    /// The hand-off point on the grid of `bed` (the one the run will follow it on, its seabed as
    /// the solver will have it at `tide`), checked before the run starts.
    fn new(
        bed: &Bed,
        tide: f64,
        line: HandoffLine,
        offset: f64,
        (height, period): (f64, f64),
        dir: &std::path::Path,
    ) -> Result<Self, Error> {
        let g = bed.grid();
        let (row, at) = handoff_point(bed, tide, line).ok_or_else(|| {
            setup(format!(
                "along y = {} m the water never stays shallower than {} m before the shore, \
                 inside the grid",
                line.y, line.depth
            ))
        })?;
        // A nested run starts its fine grid far enough offshore for this (see [`layout`]),
        // unless the wave-maker is in the way; refuse now rather than after the run. A 2.5 m,
        // 16 s swell handed over at 9 m on Pipeline ran 11 minutes and saved a line the slice
        // then refused.
        let need = handoff_reach(period, line.depth);
        let behind = at as f64 * g.dx;
        if behind < need {
            return Err(setup(format!(
                "along y = {} m the {} m hand-off point is only {behind:.0} m inside the grid, \
                 and a slice needs about {need:.0} m of the line behind it; hand off at a \
                 shallower --handoff-depth",
                line.y, line.depth
            )));
        }
        Ok(Self {
            line,
            tide,
            height,
            path: dir.join(format!("handoff_y{}.json", line.y)),
            offset,
            row,
            at,
            history: [0.0; 3],
            period,
            highest: 0.0,
            doc: None,
        })
    }

    /// Look at the line after a step; save it if, after `settled`, a crest has just passed.
    fn check(&mut self, stage: &Stage, settled: f64) -> Result<(), Error> {
        if self.doc.is_some() {
            return Ok(());
        }
        let g = stage.bed.grid();
        let (s, b) = (&stage.state, &stage.solver.bed.b);
        let k = |i: usize| g.idx(GHOST + i, GHOST + self.row);
        let eta = |i: usize| s.h[k(i)] + b[k(i)];
        self.history = [self.history[1], self.history[2], eta(self.at)];
        if s.time >= settled - self.period {
            self.highest = self.highest.max(self.history[2]);
        }
        let [a, top, c] = self.history;
        let crest = top > a && c < top && top > 0.0 && top >= CREST_SHARE * self.highest;
        if s.time < settled || !crest {
            return Ok(());
        }
        let x = |i: usize| self.offset + (i as f64 + 0.5) * g.dx;
        let doc = serde_json::json!({
            "format": "wavesim-handoff",
            "version": 1,
            "tide_m": self.tide,
            "wave_height_m": self.height,
            "wave_period_s": self.period,
            "y": self.line.y,
            "row_y": (self.row as f64 + 0.5) * g.dy,
            "depth": self.line.depth,
            "time": s.time,
            "crest": x(self.at),
            "x": (0..g.nx).map(x).collect::<Vec<_>>(),
            "eta": (0..g.nx).map(|i| if s.h[k(i)] > 1e-3 { eta(i) } else { 0.0 }).collect::<Vec<_>>(),
            "ubar": (0..g.nx)
                .map(|i| if s.h[k(i)] > 1e-3 { s.hu[k(i)] / s.h[k(i)] } else { 0.0 })
                .collect::<Vec<_>>(),
            "bed": (0..g.nx).map(|i| b[k(i)]).collect::<Vec<_>>(),
        });
        self.doc = Some(doc);
        Ok(())
    }

    /// Write the saved line, once the run has ended on `stage`, the grid it was watched on. If
    /// the waves broke anywhere seaward of the hand-off point on its row in the settled sea (a
    /// cell the run counts as breaking, at any step of the last [`BREAKS_SHOWN`] periods), from
    /// column `from` on (past the fine grid's relaxation zone, whose waves are the coarse run's,
    /// or the wave-maker's own bump; at the fine grid's very edge a 5 m swell on Pipeline read
    /// as breaking 17% of the time, in 24 m of water), the
    /// saved wave had already broken once: the file says where (`broke_seaward_at`, in the bed
    /// file's frame), a slice refuses it, and the warning returned says so. A crest's height
    /// alone does not show this, since a wave that has broken and re-formed is low again: on
    /// Pipeline a 5 m swell broke on the outer reef at y = 511.5 m, 57 m seaward of its 12 m
    /// hand-off point. `None` for a line never saved.
    fn finish(&self, stage: &Stage, from: usize) -> Result<Option<String>, Error> {
        let Some(doc) = &self.doc else {
            return Ok(None);
        };
        let g = stage.bed.grid();
        let first =
            (from..self.at).find(|&i| stage.stats.breaking_seconds[self.row * g.nx + i] > 0.0);
        let x = first.map(|i| self.offset + (i as f64 + 0.5) * g.dx);
        let mut doc = doc.clone();
        doc["broke_seaward_at"] = serde_json::json!(x);
        let text = serde_json::to_string(&doc).expect("numbers serialise");
        std::fs::write(&self.path, text + "\n")
            .map_err(|e| setup(format!("{}: {e}", self.path.display())))?;
        Ok(first.map(|i| {
            format!(
                "along y = {} m the waves broke {:.0} m seaward of the {} m hand-off point, so the \
                 wave saved there had already broken once and a slice will refuse it",
                self.line.y,
                (self.at - i) as f64 * g.dx,
                self.line.depth
            )
        }))
    }
}

/// Where the forcing goes and how long to run, worked out from the bed and the options.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Plan {
    /// Columns at the offshore end of the bed that the run leaves out: the wave-maker and its
    /// sponge do not need them.
    pub crop: usize,
    /// Position of the wave-maker line in metres along +x of the bed file (not of the cropped
    /// run).
    pub maker_x: f64,
    /// Still-water depth at the maker, along the middle row.
    pub maker_depth: f64,
    /// The shallowest still-water depth along the wave-maker line.
    pub maker_depth_min: f64,
    /// The second harmonic a sinusoid leaves out there, relative to the wave, at the shallowest
    /// point of the line; at most [`MAX_SECOND_HARMONIC`].
    pub second_harmonic: f64,
    /// Wavelength at the maker in metres.
    pub wavelength: f64,
    /// Width in cells of the offshore sponge.
    pub sponge_offshore: usize,
    /// Simulated seconds: the options' duration, or else long enough for the swell to ramp up
    /// ([`RAMP_PERIODS`]), reach the shore along the middle row at its group speed, settle
    /// ([`SETTLE_PERIODS`]) and break [`BREAKS_SHOWN`] more times, which the statistics record.
    pub duration: f64,
}

/// The largest second harmonic, relative to the wave, that the sinusoidal wave-maker may leave
/// out where it stands.
///
/// A wave of finite height has sharper crests and flatter troughs than a sinusoid: to second
/// order (Stokes) a second harmonic is bound to it, and it grows quickly as the water gets
/// shallow (the Ursell number). Where it is large, as on a shelf a swell has to cross before
/// it reaches the reef, the sinusoid is the wrong wave: it sheds the harmonic it lacks as a
/// free wave, which beats with the swell and moves where the waves break. So the wave-maker
/// goes no shallower than where that harmonic is a tenth of the wave, and the shoaling that
/// steepens the swell from there on is the model's own.
pub const MAX_SECOND_HARMONIC: f64 = 0.10;

/// How many waves the statistics of a planned run record, once the surf zone has settled.
pub const BREAKS_SHOWN: f64 = 4.0;

/// The swell ramps up over this many periods. A gentle start stirs up less slow sloshing.
pub const RAMP_PERIODS: f64 = 4.0;

/// Periods a planned run waits after the first full-height wave reaches the shore before the
/// statistics start. On the Pipeline reef the waves 130 m out were still shrinking, by 4.6, 4.0,
/// 3.6, 3.4, 3.3 and 3.1 m, five periods after the first full one arrived, and the mean level
/// was still sloshing by 0.3 m: the surf zone's setup and its slow motions take a while to form.
pub const SETTLE_PERIODS: f64 = 4.0;

/// A run warns if, in the middle half of its width, the per-wave height of the cells in the sea
/// changed by more than this fraction per period over the waves its statistics recorded (the
/// median over those cells).
pub const MAX_UNSETTLED: f64 = 0.03;

/// Amplitude of the second harmonic bound to a Stokes wave of amplitude `a` and wavenumber `k`
/// in still-water depth `h`, relative to `a`: `(ka/4) cosh(kh) (2 + cosh 2kh) / sinh^3(kh)`.
/// It tends to `ka/2` in deep water and to `3a / (4 k^2 h^3)` in shallow water.
pub fn second_harmonic(a: f64, k: f64, h: f64) -> f64 {
    let kh = k * h;
    0.25 * k * a * kh.cosh() * (2.0 + (2.0 * kh).cosh()) / kh.sinh().powi(3)
}

pub struct Progress {
    pub time: f64,
    pub duration: f64,
    pub steps: u64,
    pub frames: usize,
    /// Highest water surface above still water among wet cells, in metres.
    pub max_rise: f64,
}

/// Where the fine grid of a nested run goes, worked out from the bed and the options.
///
/// The coarse run carries the swell from its wave-maker across the shelf on cells twice as
/// large, where the fifth-order scheme keeps its height; the fine run covers the reef and the
/// shore, across the bed's whole width, on the bed's own cells. Along its offshore edge a
/// relaxation zone pulls it towards the coarse run, which brings the swell in and lets what the
/// reef sends back out. Its sides are walls in the same places as the coarse run's, so the two
/// mirror the bed alike; relaxing the sides towards the coarse run instead imposed the coarse
/// surf zone, which it cannot resolve, on the fine one.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Fine {
    /// First column of the bed file that the fine grid covers; it runs to the last. A wavelength
    /// at `edge_depth` seaward of where the reef begins, or further where a hand-off point needs
    /// more of its line behind it (see `RunOptions::handoff`).
    pub x0: usize,
    /// The still-water depth that sets where the reef begins: the deeper of
    /// [`FINE_DEPTH_PER_HEIGHT`] wave heights, and the depth where the swell is
    /// [`CELLS_PER_WAVELENGTH`] coarse cells long. The relaxation zone lies seaward of it.
    pub edge_depth: f64,
    /// Width in fine cells of the relaxation zone along the offshore edge: a wavelength at
    /// `edge_depth`.
    pub zone_offshore: usize,
    /// When the fine run starts, in simulated seconds: two periods before the swell's leading
    /// edge reaches it at the group speed. Until then its water is still.
    pub start: f64,
}

/// The grids of a run: the one with the wave-maker, and for a nested run the fine one.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Layout {
    /// The grid with the wave-maker: the bed's own cells, or twice as large for a nested run.
    pub coarse: Plan,
    pub fine: Option<Fine>,
}

/// A nested run's fine grid starts no shallower than this many wave heights, so that the coarse
/// run never breaks inside the zone that drives the fine one. The breaking switch starts to act
/// where the crest is 0.43 of the still-water depth; a shoaled crest is about 0.7 wave heights
/// up, so that is about 1.6 wave heights of water, and this leaves half as much again. The run
/// checks it: it warns if the swell broke inside the zone after all.
pub const FINE_DEPTH_PER_HEIGHT: f64 = 2.5;

/// ...and no shallower than where the swell is this many coarse cells long, which the
/// fifth-order scheme carries a kilometre without losing height.
pub const CELLS_PER_WAVELENGTH: f64 = 20.0;

#[derive(Debug)]
pub struct Summary {
    /// Steps of both grids together.
    pub steps: u64,
    /// Steps and wall-clock seconds of the coarse grid, and of the fine one in a nested run.
    pub coarse_steps: u64,
    pub coarse_seconds: f64,
    pub fine_steps: u64,
    pub fine_seconds: f64,
    pub frames: usize,
    pub wall_seconds: f64,
    pub max_rise: f64,
    /// The run's header; for a nested run, the fine run's.
    pub header: PathBuf,
    /// The coarse run's header in a nested run.
    pub coarse_header: Option<PathBuf>,
    pub layout: Layout,
    /// How hard the dispersive solves worked, or `None` for shallow water.
    pub dispersion: Option<DispersionStats>,
    /// The run hit its wall-clock limit before reaching `duration`; the frames written so
    /// far are a valid, shorter run.
    pub truncated: bool,
    /// Things the run noticed that make its answer less trustworthy.
    pub warnings: Vec<String>,
}

const SPONGE_STRENGTH: f64 = 1.5;
const SIGMA_CELLS: f64 = 2.0;

fn setup(msg: impl Into<String>) -> Error {
    Error::Setup(msg.into())
}

fn validate(opts: &RunOptions) -> Result<(), Error> {
    let positive = [
        ("height", opts.height),
        ("period", opts.period),
        ("duration", opts.duration.unwrap_or(1.0)),
        ("frame interval", opts.frame_interval),
    ];
    for (name, v) in positive {
        if !(v.is_finite() && v > 0.0) {
            return Err(setup(format!("{name} must be a positive number, got {v}")));
        }
    }
    if !(opts.manning.is_finite() && opts.manning >= 0.0 && opts.tide.is_finite()) {
        return Err(setup("manning must be >= 0 and tide must be a number"));
    }
    if opts.breaking_viscosity && !opts.dispersive {
        return Err(setup(
            "the breaking viscosity follows the dispersive model's breaking fronts; plain \
             shallow water (--dispersive false) has none, its shocks are the breaking",
        ));
    }
    if opts.breaking_viscosity && !opts.handoff.is_empty() {
        return Err(setup(
            "a run with the breaking viscosity cannot hand a wave over yet: the slice brings its \
             swell in without it, and the two would disagree about the wave",
        ));
    }
    if opts.shallow_inside.is_some() {
        if !opts.dispersive {
            return Err(setup(
                "shallow water inside the break changes a dispersive run; with --dispersive \
                 false the whole run is shallow water already",
            ));
        }
        if opts.breaking_viscosity {
            return Err(setup(
                "shallow water inside the break and the breaking viscosity are two different \
                 fixes for the surf zone; choose one",
            ));
        }
        if !opts.handoff.is_empty() {
            return Err(setup(
                "a run with shallow water inside the break cannot hand a wave over: the slice \
                 would break the wave its own way",
            ));
        }
    }
    Ok(())
}

/// Decide where the wave-maker and the sponge go, and how long to run.
///
/// Coming from offshore, the wave-maker goes in the last column before the second harmonic a
/// sinusoid leaves out exceeds [`MAX_SECOND_HARMONIC`] anywhere along the line: as close to the
/// reef as a sinusoid is still the right wave.
pub fn plan(bed: &Bed, opts: &RunOptions) -> Result<Plan, Error> {
    validate(opts)?;
    let grid = bed.grid();
    let shifted = bed.bathymetry(opts.tide);
    let depth = |i: usize, j: usize| -shifted.b[grid.idx(GHOST + i, GHOST + j)];
    let shallowest = |i: usize| {
        (0..grid.ny)
            .map(|j| depth(i, j))
            .fold(f64::INFINITY, f64::min)
    };
    let omega = std::f64::consts::TAU / opts.period;
    let a = opts.height / 2.0;
    // The dispersive model has no wave of this frequency once omega^2 h / g reaches 3.
    let too_short = |h: f64| opts.dispersive && omega * omega * h / G >= 3.0;
    let harmonic = |h: f64| second_harmonic(a, linear_wave(omega, h, opts.dispersive).k, h);
    let sinusoid_fits = |h: f64| h > 0.0 && !too_short(h) && harmonic(h) <= MAX_SECOND_HARMONIC;

    let offshore = shallowest(0);
    if too_short(offshore) {
        return Err(setup(format!(
            "a {} s wave is too short for the dispersive model in the {offshore:.1} m of water \
             offshore; use a longer --period, or a bed clipped shallower offshore",
            opts.period
        )));
    }
    if !sinusoid_fits(offshore) {
        return Err(setup(format!(
            "the bed is only {offshore:.1} m deep at its offshore edge at this tide, where a {} m, \
             {} s swell is far from a sinusoid (its second harmonic is {:.0}% of it, the limit is \
             {:.0}%); fetch a bed that reaches deeper water (offshore_m in spots.toml)",
            opts.height,
            opts.period,
            100.0 * harmonic(offshore.max(1e-3)),
            100.0 * MAX_SECOND_HARMONIC
        )));
    }
    let i = (1..grid.nx)
        .find(|&i| !sinusoid_fits(shallowest(i)))
        .map_or(grid.nx - 1, |i| i - 1);
    let maker_x = (i as f64 + 0.5) * grid.dx;
    let h = depth(i, grid.ny / 2);
    let wavelength = std::f64::consts::TAU / linear_wave(omega, h, opts.dispersive).k;

    let sponge_offshore =
        ((1.5 * wavelength / grid.dx).ceil() as usize).clamp(4, (grid.nx / 3).max(4));
    let needed = sponge_offshore as f64 * grid.dx + 4.0 * SIGMA_CELLS * grid.dx;
    if maker_x < needed {
        return Err(setup(format!(
            "no room for the offshore sponge: the wave-maker would sit at x = {maker_x:.0} m but \
             needs {needed:.0} m behind it; fetch a bed that reaches further offshore"
        )));
    }

    // Time for the swell to reach the shore along the middle row, at its linear group speed
    // (in water at least half a metre deep, so the last cells before the shore do not count
    // for more than they should).
    let travel: f64 = (i..grid.nx)
        .map(|n| depth(n, grid.ny / 2))
        .take_while(|&d| d > 0.0)
        .map(|d| grid.dx / linear_wave(omega, d.max(0.5), opts.dispersive).group_speed)
        .sum();
    let duration = opts
        .duration
        .unwrap_or((RAMP_PERIODS + SETTLE_PERIODS + BREAKS_SHOWN) * opts.period + travel);

    Ok(Plan {
        crop: ((maker_x - needed) / grid.dx).floor() as usize,
        maker_x,
        maker_depth: h,
        maker_depth_min: shallowest(i),
        second_harmonic: harmonic(shallowest(i)),
        wavelength,
        sponge_offshore,
        duration,
    })
}

/// Lay out the grids of a run: [`plan`] alone, or for a nested run the plan on cells twice
/// as large and the [`Fine`] grid.
pub fn layout(bed: &Bed, opts: &RunOptions) -> Result<Layout, Error> {
    if !opts.nested {
        return Ok(Layout {
            coarse: plan(bed, opts)?,
            fine: None,
        });
    }
    let coarse_bed = bed.coarsen(2);
    let coarse = plan(&coarse_bed, opts)?;
    let (grid, dxc) = (bed.grid(), coarse_bed.header.dx);
    let shifted = bed.bathymetry(opts.tide);
    let depth = |i: usize, j: usize| -shifted.b[grid.idx(GHOST + i, GHOST + j)];
    let shallowest = |i: usize| {
        (0..grid.ny)
            .map(|j| depth(i, j))
            .fold(f64::INFINITY, f64::min)
    };
    let omega = std::f64::consts::TAU / opts.period;
    let wavelength = |h: f64| std::f64::consts::TAU / linear_wave(omega, h, opts.dispersive).k;

    let cells = wavelength(coarse.maker_depth) / dxc;
    if cells < CELLS_PER_WAVELENGTH {
        return Err(setup(format!(
            "on cells of {dxc} m a {} s swell is only {cells:.0} cells long even at the wave-maker, \
             too coarse to carry it ({CELLS_PER_WAVELENGTH} are needed); run on one grid with \
             --single",
            opts.period
        )));
    }
    // The depth where the swell is CELLS_PER_WAVELENGTH coarse cells long; wavelength grows
    // with depth, so step down from the maker's depth until it is shorter.
    let mut resolved = coarse.maker_depth;
    while resolved > 0.5 && wavelength(resolved - 0.1) >= CELLS_PER_WAVELENGTH * dxc {
        resolved -= 0.1;
    }
    let edge_depth = (FINE_DEPTH_PER_HEIGHT * opts.height).max(resolved);
    let lambda = wavelength(edge_depth);
    let zone_offshore = (lambda / grid.dx).ceil() as usize;

    // The fine grid must not reach back into the wave-maker's own bump.
    let near_field = ((coarse.maker_x + 6.0 * SIGMA_CELLS * dxc) / grid.dx).ceil() as usize;
    let edge = (near_field..grid.nx)
        .find(|&i| shallowest(i) < edge_depth)
        .ok_or_else(|| setup("the water never gets shallow enough for a reef to break on"))?;
    let mut x0 = edge.saturating_sub(zone_offshore).max(near_field);
    // Every hand-off point needs the line behind it inside the fine grid: start the grid that
    // much further offshore where one does, rather than make it hand off shallower. On Pipeline
    // a 2.5 m, 16 s swell could otherwise hand over at no more than 6.5 m on y = 421.5 m, where
    // its crest had already set off the breaking switch.
    for &line in &opts.handoff {
        if let Some((_, at)) = handoff_point(bed, opts.tide, line) {
            let need = (handoff_reach(opts.period, line.depth) / grid.dx).ceil() as usize;
            x0 = x0.min(at.saturating_sub(need).max(near_field));
        }
    }
    if grid.nx - x0 < 2 * zone_offshore {
        return Err(setup(format!(
            "the fine grid would be only {} cells long, with a relaxation zone of {zone_offshore}; \
             use a bed that reaches further onshore, or run on one grid with --single",
            grid.nx - x0
        )));
    }

    // The swell's leading edge leaves the maker at the start and reaches x0 at its group speed.
    let maker = (coarse.maker_x / grid.dx) as usize;
    let travel: f64 = (maker..x0)
        .map(|i| {
            grid.dx
                / linear_wave(omega, depth(i, grid.ny / 2).max(0.5), opts.dispersive).group_speed
        })
        .sum();
    let start = (travel - 2.0 * opts.period).max(0.0).min(coarse.duration);

    Ok(Layout {
        coarse,
        fine: Some(Fine {
            x0,
            edge_depth,
            zone_offshore,
            start,
        }),
    })
}

/// The beds the grids of `layout` run on: the coarse one, cropped, and the fine one.
///
/// Water seaward of the wave-maker deeper than the deepest point along its line is flattened to
/// that depth: it is only the sponge's, and on the Pipeline bed it was 39 m where the maker
/// stands in 27, which set the coarse grid's time step.
fn beds(bed: &Bed, layout: &Layout) -> (Bed, Option<Bed>) {
    let p = layout.coarse;
    let (mut coarse, fine) = match layout.fine {
        None => (bed.crop_x(p.crop), None),
        Some(f) => (bed.coarsen(2).crop_x(p.crop), Some(bed.crop_x(f.x0))),
    };
    let (nx, dx) = (coarse.header.nx, coarse.header.dx);
    let maker = ((p.maker_x / dx) as usize)
        .saturating_sub(p.crop)
        .min(nx - 1);
    let floor = coarse
        .elevation
        .chunks(nx)
        .map(|row| row[maker])
        .fold(f32::INFINITY, f32::min);
    for row in coarse.elevation.chunks_mut(nx) {
        for z in &mut row[..maker] {
            *z = z.max(floor);
        }
    }
    (coarse, fine)
}

/// A rough guess of how long a run will take in wall-clock seconds, so that a long one can be
/// refused before it starts. It counts each grid's cells, ghost layers included, and its steps at
/// the time step of its deepest water, at a cost per cell and step calibrated on one Apple M5:
/// the nested Pipeline run (319 x 200 cells of 6 m, then 179 x 400 of 3 m, 328 simulated seconds)
/// took 11.7 minutes on 3 threads on the efficiency cores, which are 3.5 times slower than the
/// others; a grid too small to share out runs on one thread. It errs long, by up to twice for a
/// thin 1D grid; the wall-clock limit catches what it gets wrong.
pub fn estimate_seconds(bed: &Bed, opts: &RunOptions, layout: &Layout) -> f64 {
    let one_thread = if opts.dispersive { 715e-9 } else { 357e-9 };
    let speedup = (opts.threads.clamp(1, 6) as f64).powf(0.8);
    let cores = if opts.background { 3.5 } else { 1.0 };
    // Every cell the solver stores, ghost layers included, which on a thin grid are most of
    // them; and a grid too small to share out runs on one thread.
    let stage = |bed: &Bed, seconds: f64| {
        let grid = bed.grid();
        let deepest = bed
            .elevation
            .iter()
            .fold(f64::INFINITY, |m, &z| m.min(f64::from(z)));
        let c = (G * (opts.tide - deepest).max(1.0)).sqrt();
        let dt = 0.4 / (c / grid.dx + c / grid.dy);
        let threads = if grid.cells() >= THREADED_CELLS {
            speedup
        } else {
            1.0
        };
        grid.cells() as f64 * seconds / dt * one_thread / threads
    };
    let (coarse, fine) = beds(bed, layout);
    let duration = layout.coarse.duration;
    let mut seconds = stage(&coarse, duration);
    if let (Some(fine), Some(f)) = (fine, layout.fine) {
        seconds += stage(&fine, duration - f.start);
    }
    seconds * cores
}

/// One grid being run: its solver, its water, and the run directory it writes frames to.
struct Stage {
    bed: Bed,
    solver: Solver,
    state: State,
    writer: RunWriter,
    tide: f64,
    frame_interval: f64,
    next_frame: f64,
    frames: usize,
    steps: u64,
    max_rise: f64,
    eta: Vec<f32>,
    breaking: Vec<f32>,
    stats: Stats,
    /// Where the grid starts in the bed file's frame, along x, metres.
    x0: f64,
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

/// What a grid records at every step from `from` on (the last [`BREAKS_SHOWN`] periods), rather
/// than in frames, which sample a 14 s wave only seven times a period: how long each cell spent
/// breaking, and the highest and lowest the surface got there.
struct Stats {
    from: f64,
    seconds: f64,
    breaking_seconds: Vec<f64>,
    eta_max: Vec<f64>,
    eta_min: Vec<f64>,
    now: Vec<f64>,
    phi: Vec<f64>,
    /// Crest to trough of each wave, period by period: a slow change of the mean level over
    /// the window, which the overall range above takes in, does not get into these.
    period: f64,
    next_wave: f64,
    wave_max: Vec<f64>,
    wave_min: Vec<f64>,
    waves: Vec<Vec<f64>>,
    /// The swell's first harmonic, for how much of it the shore sends back.
    harmonic: FirstHarmonic,
}

impl Stats {
    /// End the wave in progress: its crest to trough, per cell, joins the record.
    fn close_wave(&mut self) {
        let heights = self
            .wave_max
            .iter()
            .zip(&self.wave_min)
            .map(|(hi, lo)| if hi.is_finite() { hi - lo } else { 0.0 })
            .collect();
        self.waves.push(heights);
        self.wave_max.fill(f64::NEG_INFINITY);
        self.wave_min.fill(f64::INFINITY);
        self.next_wave += self.period;
    }
}

/// Heights within this fraction of a row's tallest count as a tie, and the break line takes the
/// shoreward one. On six rows of the Coxos run and four of Pipeline's 3.5 m, 16 s one, a hump
/// 300 to 450 m further out, in 10 to 12 m of water, was 1 to 2% taller than the wave where it
/// then broke.
pub const NEAR_PEAK: f64 = 0.03;

/// Where the waves break along each row of a grid of `nx` by `ny` cells: the cell where the
/// per-wave height is greatest, between column `from` and the shore, in water at least 0.3 m
/// deep at still-water level `tide` (`bed` in metres above mean sea level), or the shoreward-most
/// cell within [`NEAR_PEAK`] of it. That is the break point as laboratories define it, and on
/// Ting & Kirby's beach it is where the model's wave is tallest within 0.4 m of where the
/// laboratory saw it break, whatever the cell size. `None` for a row with no such water.
pub fn break_line(
    height: &[f64],
    bed: &[f32],
    nx: usize,
    ny: usize,
    from: usize,
    tide: f64,
) -> Vec<Option<usize>> {
    (0..ny)
        .map(|j| {
            let row = &bed[j * nx..(j + 1) * nx];
            let h = &height[j * nx..(j + 1) * nx];
            let shore = shoreline(row, from, tide);
            let wet = || (from..shore).filter(|&i| tide - f64::from(row[i]) >= 0.3);
            let tallest = wet().map(|i| h[i]).max_by(f64::total_cmp)?;
            wet().rfind(|&i| h[i] >= (1.0 - NEAR_PEAK) * tallest)
        })
        .collect()
}

/// The first column from `from` on whose bed is at or above still-water level `tide`, or the
/// row's length if there is none.
fn shoreline(row: &[f32], from: usize, tide: f64) -> usize {
    (from..row.len())
        .find(|&i| f64::from(row[i]) >= tide)
        .unwrap_or(row.len())
}

/// How a wave breaks, from the surf-similarity number at breaking (Battjes 1974): spilling (the
/// crest tumbles down the face, mellow) below 0.4, plunging (the lip throws forward and makes a
/// tube, heavy) from 0.4 to 2.0, surging (the wave rides up without breaking, then collapses)
/// above. A rule of thumb from laboratory beaches, not a computed shape.
#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize)]
#[serde(rename_all = "lowercase")]
pub enum Breaker {
    Spilling,
    Plunging,
    Surging,
}

impl Breaker {
    pub fn from_surf_similarity(xi: f64) -> Self {
        if xi < 0.4 {
            Self::Spilling
        } else if xi < 2.0 {
            Self::Plunging
        } else {
            Self::Surging
        }
    }
}

/// Battjes' surf-similarity number at breaking: the bed slope over the square root of the
/// wave's steepness, its height at breaking over the deep-water wavelength `g T^2 / 2 pi`.
pub fn surf_similarity(slope: f64, height: f64, period: f64) -> f64 {
    let deep_wavelength = G * period * period / std::f64::consts::TAU;
    slope / (height / deep_wavelength).sqrt()
}

/// Where and how the waves break on one row.
#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize)]
pub struct BreakPoint {
    #[serde(skip)]
    pub column: usize,
    /// Metres along x of the run's grid.
    pub x_m: f64,
    /// Still-water depth there.
    pub depth_m: f64,
    /// Crest-to-trough height there, per wave.
    pub height_m: f64,
    /// The bed's mean rise per metre over the half wavelength seaward of the break point (a long
    /// wave's, `T sqrt(g h)`, at the breaking depth): the slope the breaking wave meets.
    pub slope: f64,
    pub surf_similarity: f64,
    /// Battjes' type from `surf_similarity`. It assumes the wave breaks where it is tallest, so
    /// on a `shore_break` row it says little.
    pub breaker: Breaker,
    /// The reflected swell's amplitude over the incident one, over the wavelength seaward of the
    /// break point ([`reflection`]); `None` for a run without the first harmonic, or where that
    /// stretch is too short or too shallow to fit. Where it is large the height includes the
    /// reflected wave: on an antinode, up to `1 + reflection` times the incident one.
    pub reflection: Option<f64>,
    /// The shoreline is less than half a wavelength (the model's, at the breaking depth) beyond
    /// the break point: the wave breaks onto the shore, not over a reef or a bar in front of it.
    /// 68 of the 200 rows of the Coxos run against the rocks (48 at low tide), none of Pipeline's
    /// 2.5 and 3.5 m swells.
    pub shore_break: bool,
}

/// [`break_line`], with how each row's waves break: a grid of cells `dx` metres along x and a
/// swell of period `period`, and, if the run recorded it, the swell's first harmonic per cell
/// (from [`FirstHarmonic::amplitudes`]) for the [`reflection`]. A row whose bed falls towards the
/// shore where it breaks gets a slope of zero, and spills.
#[allow(clippy::too_many_arguments)]
pub fn break_points(
    height: &[f64],
    bed: &[f32],
    nx: usize,
    ny: usize,
    dx: f64,
    from: usize,
    tide: f64,
    period: f64,
    harmonic: Option<&[(f64, f64)]>,
) -> Vec<Option<BreakPoint>> {
    let omega = std::f64::consts::TAU / period;
    break_line(height, bed, nx, ny, from, tide)
        .into_iter()
        .enumerate()
        .map(|(j, cell)| {
            let i = cell?;
            let row = &bed[j * nx..(j + 1) * nx];
            let depth = tide - f64::from(row[i]);
            let back =
                ((0.5 * period * (G * depth).sqrt() / dx).round() as usize).clamp(1, i.max(1));
            let slope = (f64::from(row[i]) - f64::from(row[i - back.min(i)])) / (back as f64 * dx);
            let slope = slope.max(0.0);
            let h = height[j * nx + i];
            let xi = surf_similarity(slope, h, period);
            // The model's wavelength there; a break too deep for it to carry the swell (not one
            // a run makes) takes the deep-water one.
            let wavelength = if omega * omega * depth / G < 3.0 {
                std::f64::consts::TAU / linear_wave(omega, depth, true).k
            } else {
                G * period * period / std::f64::consts::TAU
            };
            let shore = shoreline(row, i, tide);
            let reflection = harmonic.and_then(|a| {
                let start = i
                    .saturating_sub((wavelength / dx).round() as usize)
                    .max(from);
                let depths: Vec<f64> = row[start..i].iter().map(|&b| tide - f64::from(b)).collect();
                reflection(&a[j * nx + start..j * nx + i], &depths, dx, period)
            });
            Some(BreakPoint {
                column: i,
                x_m: (i as f64 + 0.5) * dx,
                depth_m: depth,
                height_m: h,
                slope,
                surf_similarity: xi,
                breaker: Breaker::from_surf_similarity(xi),
                reflection,
                shore_break: shore < nx && ((shore - i) as f64) * dx < 0.5 * wavelength,
            })
        })
        .collect()
}

/// The swell's first harmonic in every cell: the least-squares fit of
/// `eta = m + a cos(w t) + b sin(w t)` over the samples given, weighted by the time each stands
/// for (a step's `dt`, or 1 for evenly spaced frames), as the complex amplitude `a - i b`. A wave
/// travelling along +x, `cos(w t - k x)`, then reads `exp(-i k x)`.
pub struct FirstHarmonic {
    omega: f64,
    /// Sums of `w`, `w cos`, `w sin`, `w cos^2`, `w cos sin` and `w sin^2` over the samples.
    moments: [f64; 6],
    /// Sums of `w eta`, `w eta cos` and `w eta sin`, per cell.
    sums: Vec<[f64; 3]>,
}

impl FirstHarmonic {
    pub fn new(period: f64, cells: usize) -> Self {
        Self {
            omega: std::f64::consts::TAU / period,
            moments: [0.0; 6],
            sums: vec![[0.0; 3]; cells],
        }
    }

    /// Start a sample at time `t` of weight `w`; pass what it returns to [`FirstHarmonic::add`]
    /// for each cell.
    pub fn weights(&mut self, t: f64, w: f64) -> [f64; 3] {
        let (s, c) = (self.omega * t).sin_cos();
        for (m, v) in self
            .moments
            .iter_mut()
            .zip([1.0, c, s, c * c, c * s, s * s])
        {
            *m += w * v;
        }
        [w, w * c, w * s]
    }

    pub fn add(&mut self, cell: usize, eta: f64, weights: [f64; 3]) {
        for (sum, w) in self.sums[cell].iter_mut().zip(weights) {
            *sum += w * eta;
        }
    }

    /// `(a, -b)` per cell, or `None` if the samples cannot separate a mean, a cosine and a sine
    /// (less than about half a period of them).
    pub fn amplitudes(&self) -> Option<Vec<(f64, f64)>> {
        let [s, c, n, cc, cs, ss] = self.moments;
        let m = [[s, c, n], [c, cc, cs], [n, cs, ss]];
        let cof = |r: usize, k: usize| {
            let (r1, r2) = ((r + 1) % 3, (r + 2) % 3);
            let (k1, k2) = ((k + 1) % 3, (k + 2) % 3);
            m[r1][k1] * m[r2][k2] - m[r1][k2] * m[r2][k1]
        };
        let det = (0..3).map(|k| m[0][k] * cof(0, k)).sum::<f64>();
        // The cosine and sine rows of the inverse; for whole periods `det` is `s^3 / 4`.
        if det.is_nan() || det <= 1e-3 * s * s * s / 4.0 {
            return None;
        }
        let inv = |r: usize, k: usize| cof(k, r) / det;
        Some(
            self.sums
                .iter()
                .map(|e| {
                    let row = |r: usize| (0..3).map(|k| inv(r, k) * e[k]).sum::<f64>();
                    (row(1), -row(2))
                })
                .collect(),
        )
    }
}

/// How much of the swell comes back: the amplitude of a wave travelling towards -x over that of
/// one travelling towards +x, fitted by least squares to the first harmonic `amplitude` (as
/// [`FirstHarmonic::amplitudes`] gives it) along consecutive cells `dx` apart with still-water
/// `depth`. Both waves take the model's own linear phase `integral of k dx`, and both shoal as
/// `1 / sqrt(c_g)`, as energy flux conserved along the row has them do. `None` if a cell is under
/// 0.3 m deep or too deep for the model to carry the swell, or the stretch is too short to tell
/// the two waves apart (under about a third of a wavelength).
///
/// Near the break the waves are too steep for this: a fit over 60 m around each cell of
/// Pipeline's reef raised the heights there by a third. A wavelength seaward of the break point,
/// where they are still smooth, it gives 0.26 (median) against the rocks at Coxos and 0.06 to
/// 0.10 at Pipeline.
pub fn reflection(amplitude: &[(f64, f64)], depth: &[f64], dx: f64, period: f64) -> Option<f64> {
    let omega = std::f64::consts::TAU / period;
    if amplitude.len() != depth.len() || depth.is_empty() {
        return None;
    }
    let mut phase = 0.0;
    // Sums of |u|^2 (= |v|^2), conj(u) v, conj(u) A and conj(v) A, where u = s exp(-i phase)
    // is the incident wave's shape and v = s exp(i phase) the reflected one's.
    let (mut uu, mut uv, mut ua, mut va) = (0.0, (0.0, 0.0), (0.0, 0.0), (0.0, 0.0));
    for (&(re, im), &h) in amplitude.iter().zip(depth) {
        if h.is_nan() || h < 0.3 || omega * omega * h / G >= 3.0 {
            return None;
        }
        let wave = linear_wave(omega, h, true);
        let mid = phase + 0.5 * wave.k * dx;
        phase += wave.k * dx;
        let s2 = 1.0 / wave.group_speed;
        let s = s2.sqrt();
        let (sin, cos) = mid.sin_cos();
        uu += s2;
        uv = (uv.0 + s2 * (2.0 * mid).cos(), uv.1 + s2 * (2.0 * mid).sin());
        // conj(u) A = s exp(i phase) A, conj(v) A = s exp(-i phase) A.
        ua = (
            ua.0 + s * (cos * re - sin * im),
            ua.1 + s * (cos * im + sin * re),
        );
        va = (
            va.0 + s * (cos * re + sin * im),
            va.1 + s * (cos * im - sin * re),
        );
    }
    // [uu uv; conj(uv) uu] [incident; reflected] = [ua; va].
    let det = uu * uu - (uv.0 * uv.0 + uv.1 * uv.1);
    // Three-quarters for a third of a wavelength, near 1 for half of one or more.
    if det.is_nan() || det <= 0.75 * uu * uu {
        return None;
    }
    let mul = |a: (f64, f64), b: (f64, f64)| (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0);
    let (uv_va, conj_uv_ua) = (mul(uv, va), mul((uv.0, -uv.1), ua));
    let incident = (uu * ua.0 - uv_va.0, uu * ua.1 - uv_va.1);
    let reflected = (uu * va.0 - conj_uv_ua.0, uu * va.1 - conj_uv_ua.1);
    let size = |z: (f64, f64)| z.0.hypot(z.1);
    (size(incident) > 0.0).then(|| size(reflected) / size(incident))
}

/// A cell reads as breaking where the breaking field is at least this.
pub const BREAKING: f64 = 0.8;

impl Stage {
    fn new(
        bed: Bed,
        solver: Solver,
        out: &std::path::Path,
        settings: serde_json::Value,
        start: f64,
        stats_from: f64,
        opts: &RunOptions,
    ) -> Result<Self, Error> {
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
            tide: opts.tide,
            frame_interval: opts.frame_interval,
            next_frame: (start / opts.frame_interval - 1e-9).ceil() * opts.frame_interval,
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
                now: vec![0.0; cells],
                phi: Vec::new(),
                period: opts.period,
                next_wave: stats_from.max(start) + opts.period,
                wave_max: vec![f64::NEG_INFINITY; cells],
                wave_min: vec![f64::INFINITY; cells],
                waves: Vec::new(),
                harmonic: FirstHarmonic::new(opts.period, cells),
            },
            x0,
            watch,
        })
    }

    /// Record the statistics for a step of `dt` that has just ended (for the fine grid, after
    /// its relaxation zone has pulled it towards the coarse run).
    fn record(&mut self, dt: f64) {
        let st = &mut self.stats;
        let inside = dt.min(self.state.time - st.from);
        if inside <= 0.0 {
            return;
        }
        self.solver
            .breaking_into(&mut self.state, &mut st.phi, &mut st.now);
        if self.state.time > st.next_wave + 1e-9 {
            st.close_wave();
        }
        let grid = self.bed.grid();
        let weights = st.harmonic.weights(self.state.time, inside);
        for (n, (i, j)) in grid.interior().enumerate() {
            let eta = self.state.h[grid.idx(i, j)] + f64::from(self.bed.elevation[n]);
            st.harmonic.add(n, eta, weights);
            st.eta_max[n] = st.eta_max[n].max(eta);
            st.eta_min[n] = st.eta_min[n].min(eta);
            st.wave_max[n] = st.wave_max[n].max(eta);
            st.wave_min[n] = st.wave_min[n].min(eta);
            if st.now[n] >= BREAKING {
                st.breaking_seconds[n] += inside;
            }
        }
        st.seconds += inside;
    }

    /// The mean crest-to-trough height of the waves recorded, per cell, or `None` before one
    /// whole wave has passed.
    fn wave_height(&self) -> Option<Vec<f64>> {
        let waves = &self.stats.waves;
        let first = waves.first()?;
        Some(
            (0..first.len())
                .map(|n| waves.iter().map(|w| w[n]).sum::<f64>() / waves.len() as f64)
                .collect(),
        )
    }

    /// How much the per-wave height still changed from the first wave recorded to the last, per
    /// period: the median over the cells of the middle half of the width with at least 0.3 m of
    /// wave, or `None` with fewer than two waves.
    fn unsettled(&self) -> Option<f64> {
        let waves = &self.stats.waves;
        if waves.len() < 2 {
            return None;
        }
        let (first, last) = (&waves[0], &waves[waves.len() - 1]);
        let g = self.bed.grid();
        let mut change: Vec<f64> = (g.ny / 4..g.ny - g.ny / 4)
            .flat_map(|j| (0..g.nx).map(move |i| j * g.nx + i))
            .filter(|&n| first[n] > 0.3)
            .map(|n| (last[n] / first[n] - 1.0).abs() / (waves.len() - 1) as f64)
            .collect();
        if change.is_empty() {
            return None;
        }
        change.sort_by(f64::total_cmp);
        Some(change[change.len() / 2])
    }

    /// The fraction of the recorded time each cell spent breaking.
    fn breaking_fraction(&self) -> Vec<f64> {
        let t = self.stats.seconds.max(f64::MIN_POSITIVE);
        self.stats.breaking_seconds.iter().map(|s| s / t).collect()
    }

    fn time(&self) -> f64 {
        self.state.time
    }

    /// Write a frame if one is due; the breaking field is returned for a look at it.
    fn frame_if_due(&mut self) -> Result<bool, Error> {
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
    fn next_dt(&mut self, until: f64) -> Result<f64, Error> {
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

    fn advance(&mut self, dt: f64) {
        self.solver.step(&mut self.state, dt);
        self.steps += 1;
    }

    /// One step of [`Stage::next_dt`], recorded.
    fn step(&mut self, until: f64) -> Result<(), Error> {
        let dt = self.next_dt(until)?;
        self.advance(dt);
        self.record(dt);
        Ok(())
    }

    /// Write the statistics, the break line from column `break_from` on, and the header.
    /// Returns the header's path and [`Stage::unsettled`].
    fn finish(
        mut self,
        truncated: bool,
        notes: &[(&str, serde_json::Value)],
        break_from: usize,
    ) -> Result<(PathBuf, Option<f64>), Error> {
        if truncated {
            self.writer.note("truncated", serde_json::json!(true));
            self.writer
                .note("stopped_at_s", serde_json::json!(self.state.time));
        }
        for (key, value) in notes {
            self.writer.note(key, value.clone());
        }
        if self.state.time >= self.stats.next_wave - 1e-9 {
            self.stats.close_wave();
        }
        let unsettled = self.unsettled();
        if self.stats.seconds > 0.0 {
            let f32s = |v: &[f64]| v.iter().map(|&x| x as f32).collect::<Vec<f32>>();
            let fraction = f32s(&self.breaking_fraction());
            let (high, low) = (f32s(&self.stats.eta_max), f32s(&self.stats.eta_min));
            let from = self.stats.from;
            let harmonic = self.stats.harmonic.amplitudes();
            let (re, im): (Vec<f32>, Vec<f32>) = harmonic
                .iter()
                .flatten()
                .map(|&(a, b)| (a as f32, b as f32))
                .unzip();
            match self.wave_height() {
                Some(height) => {
                    let g = self.bed.grid();
                    let points = break_points(
                        &height,
                        &self.bed.elevation,
                        g.nx,
                        g.ny,
                        g.dx,
                        break_from,
                        self.tide,
                        self.stats.period,
                        harmonic.as_deref(),
                    );
                    self.writer.note("break_line", serde_json::json!(points));
                    self.writer
                        .note("waves_recorded", serde_json::json!(self.stats.waves.len()));
                    if let Some(u) = unsettled {
                        self.writer
                            .note("unsettled_per_period", serde_json::json!(u));
                    }
                    let height = f32s(&height);
                    let (mut names, mut blocks) = (
                        vec!["break_fraction", "eta_max", "eta_min", "wave_height"],
                        vec![&fraction[..], &high, &low, &height],
                    );
                    if harmonic.is_some() {
                        names.extend(["harmonic_re", "harmonic_im"]);
                        blocks.extend([&re[..], &im]);
                    }
                    self.writer
                        .write_stats(&names, &blocks, from, self.state.time)?;
                }
                None => self.writer.write_stats(
                    &["break_fraction", "eta_max", "eta_min"],
                    &[&fraction, &high, &low],
                    from,
                    self.state.time,
                )?,
            }
        }
        Ok((self.writer.finish()?, unsettled))
    }
}

/// The solver for `bed`, a crop whose first column starts `x0` metres into the bed file.
fn solver_for(bed: &Bed, x0: f64, opts: &RunOptions) -> Solver {
    let solver = Solver::new(bed.grid(), bed.bathymetry(opts.tide)).with_manning(opts.manning);
    if opts.dispersive {
        let mut dispersion = Dispersion::default();
        if opts.breaking_viscosity {
            dispersion.breaking.viscosity = Some(EddyViscosity::default());
        }
        let solver = solver.with_order(Order::Fifth).with_dispersion(dispersion);
        match &opts.shallow_inside {
            Some(line) => {
                let cells = line.shoreward(&bed.grid(), x0);
                solver.with_shallow_cells(cells)
            }
            None => solver,
        }
    } else {
        solver
    }
}

fn model(opts: &RunOptions) -> &'static str {
    if opts.dispersive && opts.breaking_viscosity {
        "Serre-Green-Naghdi (flat-bed operator), hybrid breaking with followed fronts and \
         Kennedy et al.'s eddy viscosity, fifth-order upwind-biased scheme"
    } else if opts.dispersive && opts.shallow_inside.is_some() {
        "Serre-Green-Naghdi (flat-bed operator), hybrid breaking, plain shallow water shoreward \
         of an earlier run's break line, fifth-order upwind-biased scheme"
    } else if opts.dispersive {
        "Serre-Green-Naghdi (flat-bed operator), hybrid breaking, fifth-order upwind-biased scheme"
    } else {
        "nonlinear shallow water, MC limiter, non-dispersive"
    }
}

/// Surface elevation and velocity `(eta, u, v)` that a cell of a relaxation zone is pulled
/// towards.
type Target = (f64, f64, f64);

/// The coarse run's surface and velocity at each cell of the fine grid's relaxation zones,
/// interpolated bilinearly from the wet coarse cells around it (dry ones would put the bed's
/// height in as the surface), or no water where none of them is wet.
struct Sampler {
    /// Per zone cell: four padded coarse indices and their weights.
    corners: Vec<[(usize, f64); 4]>,
}

impl Sampler {
    fn new(zone: &Relaxation, fine: &Bed, f: &Fine, coarse: &Bed, crop: usize) -> Self {
        let (cg, fg) = (coarse.grid(), fine.grid());
        let corners = zone
            .cells()
            .map(|(i, j)| {
                // Centre of the fine cell in the bed file's frame, then in coarse cells.
                let x = (f.x0 + i - GHOST) as f64 * fg.dx + 0.5 * fg.dx;
                let y = (j - GHOST) as f64 * fg.dy + 0.5 * fg.dy;
                let cx = x / cg.dx - crop as f64 - 0.5;
                let cy = y / cg.dy - 0.5;
                let (ix, iy) = (cx.floor(), cy.floor());
                let (wx, wy) = (cx - ix, cy - iy);
                let at = |di: f64, dj: f64| {
                    let pi = ((ix + di) as isize + GHOST as isize)
                        .clamp(GHOST as isize - 1, (cg.nx + GHOST) as isize)
                        as usize;
                    let pj = ((iy + dj) as isize + GHOST as isize)
                        .clamp(GHOST as isize - 1, (cg.ny + GHOST) as isize)
                        as usize;
                    cg.idx(pi, pj)
                };
                [
                    (at(0.0, 0.0), (1.0 - wx) * (1.0 - wy)),
                    (at(1.0, 0.0), wx * (1.0 - wy)),
                    (at(0.0, 1.0), (1.0 - wx) * wy),
                    (at(1.0, 1.0), wx * wy),
                ]
            })
            .collect();
        Self { corners }
    }

    /// `(eta, u, v)` per zone cell from the coarse water `s` over the coarse bed `b`, whose
    /// ghost cells must be filled.
    fn sample(&self, s: &State, b: &[f64]) -> Vec<Target> {
        self.corners
            .iter()
            .map(|corners| {
                let (mut eta, mut u, mut v, mut weight) = (0.0, 0.0, 0.0, 0.0);
                for &(k, w) in corners {
                    if s.h[k] > 1e-3 && w > 0.0 {
                        eta += w * (s.h[k] + b[k]);
                        u += w * s.hu[k] / s.h[k];
                        v += w * s.hv[k] / s.h[k];
                        weight += w;
                    }
                }
                if weight > 0.0 {
                    (eta / weight, u / weight, v / weight)
                } else {
                    (f64::NEG_INFINITY, 0.0, 0.0)
                }
            })
            .collect()
    }
}

/// How far the run has got: the coarse grid's time, and the main run's frames.
fn progress(coarse: &Stage, fine: Option<&Stage>, duration: f64) -> Progress {
    let main = fine.unwrap_or(coarse);
    Progress {
        time: coarse.time(),
        duration,
        steps: coarse.steps + fine.map_or(0, |f| f.steps),
        frames: main.frames,
        max_rise: main.max_rise,
    }
}

/// Remove what an earlier run left in `out` that a new one might not write over: its hand-off
/// lines and, from a nested run, the coarse run. Otherwise a run that saves no line, or runs on
/// one grid, leaves the old run's line for a slice to take and the old coarse run for the spot
/// sheet's travel times, as if they were its own. Files wavesim did not write are kept; the run's
/// own files are cleared when it opens them ([`RunWriter::create`]).
fn clear_previous(out: &std::path::Path) -> Result<(), Error> {
    let io = |path: &std::path::Path| {
        let path = path.to_path_buf();
        move |source| waveio::Error::Io { path, source }
    };
    let coarse = out.join("coarse");
    waveio::remove_run(&coarse)?;
    // Only goes if nothing else is in it.
    let _ = std::fs::remove_dir(&coarse);
    let entries = match std::fs::read_dir(out) {
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(()),
        entries => entries.map_err(io(out))?,
    };
    for entry in entries {
        let path = entry.map_err(io(out))?.path();
        let name = path.file_name().and_then(|n| n.to_str()).unwrap_or("");
        if name.starts_with("handoff_y") && name.ends_with(".json") && path.is_file() {
            std::fs::remove_file(&path).map_err(io(&path))?;
        }
    }
    Ok(())
}

/// Run the simulation and write the run directory (and, for a nested run, the coarse run in
/// its `coarse` subdirectory). `on_progress` is called after every frame of the main run. An
/// earlier run in the same directory is replaced: its files are removed before the first frame,
/// so a run that stops part-way leaves no `run.json` rather than the old one, and nothing of the
/// old run survives to be read as this one's. Other files in the directory are kept.
pub fn run(opts: &RunOptions, mut on_progress: impl FnMut(&Progress)) -> Result<Summary, Error> {
    let started = Instant::now();
    let full = Bed::read(&opts.bed)?;
    let layout = layout(&full, opts)?;
    let estimate = estimate_seconds(&full, opts, &layout);
    if let Some(budget) = opts.budget_seconds
        && estimate > budget
    {
        return Err(Error::OverBudget {
            estimate,
            budget,
            threads: opts.threads,
            background: opts.background,
        });
    }
    let plan = layout.coarse;
    let (coarse_bed, fine_bed) = beds(&full, &layout);
    // The hand-off points, checked before anything is written.
    let mut catches = opts
        .handoff
        .iter()
        .map(|&line| match (&layout.fine, &fine_bed) {
            (Some(f), Some(bed)) => Catch::new(
                bed,
                opts.tide,
                line,
                f.x0 as f64 * bed.header.dx,
                (opts.height, opts.period),
                &opts.out,
            ),
            _ => Catch::new(
                &coarse_bed,
                opts.tide,
                line,
                plan.crop as f64 * coarse_bed.header.dx,
                (opts.height, opts.period),
                &opts.out,
            ),
        })
        .collect::<Result<Vec<_>, _>>()?;
    let grid = coarse_bed.grid();
    let maker_x = plan.maker_x - plan.crop as f64 * grid.dx;
    let maker = WaveMaker {
        x: maker_x,
        amplitude: opts.height / 2.0,
        period: opts.period,
        angle: 0.0,
        sigma: SIGMA_CELLS * grid.dx,
        ramp_periods: RAMP_PERIODS,
    };
    let solver = solver_for(&coarse_bed, plan.crop as f64 * coarse_bed.header.dx, opts)
        .with_wavemaker(maker)
        .with_sponge(
            Sponge::new(plan.sponge_offshore, SPONGE_STRENGTH).edges(true, false, false, false),
        );
    let settings = serde_json::json!({
        "wave_height_m": opts.height,
        "wave_period_s": opts.period,
        "tide_m": opts.tide,
        "duration_s": plan.duration,
        "frame_interval_s": opts.frame_interval,
        "maker_x_m": maker_x,
        "cropped_offshore_m": plan.crop as f64 * grid.dx,
        "maker_sigma_m": SIGMA_CELLS * grid.dx,
        // Where the wave-maker's own bump has died away. Seaward of this the surface is the
        // source and the sponge, not sea, so a viewer should start here.
        "near_field_end_m": maker_x + 6.0 * SIGMA_CELLS * grid.dx,
        "maker_depth_m": plan.maker_depth,
        "maker_depth_min_m": plan.maker_depth_min,
        "maker_second_harmonic": plan.second_harmonic,
        "sponge_offshore_cells": plan.sponge_offshore,
        // The sides are walls, which mirror the bed: on the Pipeline bed the middle half of the
        // width was right to within 4% against a domain nearly twice as wide, so a viewer
        // should show that and trim this many rows on each side.
        "side_margin_cells": grid.ny / 4,
        "manning": opts.manning,
        "direction": "along +x of the bed frame",
        "model": model(opts),
        "dispersive": opts.dispersive,
        "breaking_viscosity": opts.breaking_viscosity,
        "shallow_inside_from": opts.shallow_inside.as_ref().map(|l| l.from.display().to_string()),
    });
    let coarse_out = match layout.fine {
        Some(_) => opts.out.join("coarse"),
        None => opts.out.clone(),
    };
    let stats_from = plan.duration - BREAKS_SHOWN * opts.period;
    clear_previous(&opts.out)?;
    let mut coarse = Stage::new(
        coarse_bed,
        solver,
        &coarse_out,
        settings,
        0.0,
        stats_from,
        opts,
    )?;

    // The fine grid, its relaxation zones, and the coarse water they are pulled towards.
    let mut nest = match (layout.fine, fine_bed) {
        (Some(f), Some(bed)) => {
            let fg = bed.grid();
            let zone = Relaxation::new(
                &fg,
                &[Sponge::new(f.zone_offshore, SPONGE_STRENGTH).edges(true, false, false, false)],
            );
            let sampler = Sampler::new(&zone, &bed, &f, &coarse.bed, plan.crop);
            let settings = serde_json::json!({
                    "wave_height_m": opts.height,
                    "wave_period_s": opts.period,
                    "tide_m": opts.tide,
                    "duration_s": plan.duration,
                    "frame_interval_s": opts.frame_interval,
                    "cropped_offshore_m": f.x0 as f64 * fg.dx,
                    "side_margin_cells": fg.ny / 4,
                    "nested_in": "coarse",
                    "coarse_cell_m": coarse.bed.header.dx,
                    "fine_start_s": f.start,
                    "edge_depth_m": f.edge_depth,
                    "zone_offshore_cells": f.zone_offshore,
                    // The relaxation zone is the coarse run, not this one: a viewer should start
                    // past it.
                    "near_field_end_m": f.zone_offshore as f64 * fg.dx,
                    "sponge_offshore_cells": f.zone_offshore,
                    "manning": opts.manning,
                    "direction": "along +x of the bed frame",
                    "model": model(opts),
                    "dispersive": opts.dispersive,
                    "breaking_viscosity": opts.breaking_viscosity,
            "shallow_inside_from": opts.shallow_inside.as_ref().map(|l| l.from.display().to_string()),
                });
            let solver = solver_for(&bed, f.x0 as f64 * fg.dx, opts);
            let stage = Stage::new(bed, solver, &opts.out, settings, f.start, stats_from, opts)?;
            Some((stage, zone, sampler, f))
        }
        _ => None,
    };

    let mut truncated = false;
    let mut fine_seconds = 0.0;
    // Columns of the coarse grid under the fine grid's offshore relaxation zone.
    let zone_columns = layout.fine.map(|f| {
        let ratio = full.header.dx / coarse.bed.header.dx;
        let first = (f.x0 as f64 * ratio) as usize - plan.crop;
        let last = ((f.x0 + f.zone_offshore) as f64 * ratio).ceil() as usize - plan.crop;
        (first, last.min(coarse.bed.header.nx))
    });
    // The coarse water just before its latest step, and the zone's targets sampled at both ends
    // of that step.
    let mut before: Option<State> = None;
    let mut targets: Option<(f64, Vec<Target>, f64, Vec<Target>)> = None;
    loop {
        if opts
            .max_wall_seconds
            .is_some_and(|limit| started.elapsed().as_secs_f64() > limit)
        {
            truncated = true;
            break;
        }
        let fine_active = nest
            .as_ref()
            .is_some_and(|(_, _, _, f)| coarse.time() >= f.start - 1e-9);
        if !fine_active {
            if coarse.frame_if_due()? {
                on_progress(&progress(
                    &coarse,
                    nest.as_ref().map(|n| &n.0),
                    plan.duration,
                ));
            }
            if coarse.time() >= plan.duration - 1e-9 {
                break;
            }
            before = Some(coarse.state.clone());
            coarse.step(plan.duration)?;
            if nest.is_none() {
                for c in &mut catches {
                    c.check(&coarse, stats_from)?;
                }
            }
            continue;
        }
        let Some((fine, zone, sampler, _)) = nest.as_mut() else {
            unreachable!("the fine grid is active only in a nested run")
        };
        fine.frame_if_due()?;
        if fine.time() >= plan.duration - 1e-9 {
            coarse.frame_if_due()?;
            break;
        }
        // The fine grid's own step, with the coarse run ahead of it to bracket its end.
        let dt = fine.next_dt(plan.duration)?;
        let end = fine.time() + dt;
        while coarse.time() < end - 1e-9 {
            if coarse.frame_if_due()? {
                on_progress(&progress(&coarse, Some(fine), plan.duration));
            }
            before = Some(coarse.state.clone());
            coarse.step(plan.duration)?;
            targets = None;
        }
        let fine_started = Instant::now();
        if targets.is_none() {
            let cg = coarse.bed.grid();
            let mut then = before.clone().expect("the coarse run has stepped");
            let mut now = coarse.state.clone();
            then.fill_boundaries(&cg, false);
            now.fill_boundaries(&cg, false);
            let b = &coarse.solver.bed.b;
            targets = Some((
                then.time,
                sampler.sample(&then, b),
                now.time,
                sampler.sample(&now, b),
            ));
        }
        let (t0, from, t1, to) = targets.as_ref().expect("sampled above");
        let w = ((end - t0) / (t1 - t0)).clamp(0.0, 1.0);
        let lerp = |m: usize| {
            let (a, c) = (from[m], to[m]);
            if a.0.is_finite() && c.0.is_finite() {
                (
                    a.0 + w * (c.0 - a.0),
                    a.1 + w * (c.1 - a.1),
                    a.2 + w * (c.2 - a.2),
                )
            } else if w < 0.5 {
                a
            } else {
                c
            }
        };
        fine.advance(dt);
        let fg = fine.bed.grid();
        zone.apply(&fg, &fine.solver.bed, &mut fine.state, dt, lerp);
        fine.record(dt);
        for c in &mut catches {
            c.check(fine, stats_from)?;
        }
        fine_seconds += fine_started.elapsed().as_secs_f64();
    }

    // The coarse run must not break where it drives the fine one: under the fine grid's
    // offshore zone, in the middle half of the width, which is the part worth looking at.
    let breaking_in_zone = zone_columns.map_or(0.0, |(first, last)| {
        let (g, fraction) = (coarse.bed.grid(), coarse.breaking_fraction());
        (g.ny / 4..g.ny - g.ny / 4)
            .flat_map(|j| fraction[j * g.nx + first..j * g.nx + last].to_vec())
            .fold(0.0, f64::max)
    });
    // The coarse grid's break line starts past its wave-maker's own bump; the fine grid's past
    // its relaxation zone, which is the coarse run. So do the hand-off lines' checks.
    let past_maker = ((maker_x + 6.0 * SIGMA_CELLS * grid.dx) / grid.dx).ceil() as usize;
    let mut warnings = Vec::new();
    for c in &catches {
        let (stage, from) = match &nest {
            Some((fine, _, _, f)) => (fine, f.zone_offshore),
            None => (&coarse, past_maker),
        };
        warnings.extend(c.finish(stage, from)?);
    }
    for c in catches.iter().filter(|c| c.doc.is_none()) {
        warnings.push(format!(
            "no crest passed the hand-off point on y = {} m once the sea had settled, so nothing \
             was saved for the slice solver",
            c.line.y
        ));
    }
    if breaking_in_zone > 0.0 {
        warnings.push(format!(
            "the coarse run broke inside the fine grid's offshore relaxation zone {:.0}% of the \
             time at worst, in the middle half of the width: the fine grid should start in deeper \
             water",
            100.0 * breaking_in_zone
        ));
    }
    let coarse_steps = coarse.steps;
    let coarse_dispersion = coarse.solver.dispersion_stats();
    let (main_out, coarse_header) = match nest {
        Some((fine, _, _, f)) => {
            let (coarse_header, _) = coarse.finish(truncated, &[], past_maker)?;
            let (steps, frames, max_rise) = (fine.steps, fine.frames, fine.max_rise);
            let dispersion = fine.solver.dispersion_stats();
            let notes = [(
                "coarse_breaking_in_zone",
                serde_json::json!(breaking_in_zone),
            )];
            let (header, unsettled) = fine.finish(truncated, &notes, f.zone_offshore)?;
            (
                (header, steps, frames, max_rise, dispersion, unsettled),
                Some(coarse_header),
            )
        }
        None => {
            let (frames, max_rise) = (coarse.frames, coarse.max_rise);
            let (header, unsettled) = coarse.finish(truncated, &[], past_maker)?;
            (
                (header, 0, frames, max_rise, coarse_dispersion, unsettled),
                None,
            )
        }
    };
    let (header, fine_steps, frames, max_rise, dispersion, unsettled) = main_out;
    if let Some(u) = unsettled.filter(|&u| u > MAX_UNSETTLED) {
        warnings.push(format!(
            "the waves had not settled: their height still changed by {:.0}% per period over the \
             waves recorded (the median over the middle half); run longer with --duration",
            100.0 * u
        ));
    }
    let wall_seconds = started.elapsed().as_secs_f64();
    Ok(Summary {
        steps: coarse_steps + fine_steps,
        coarse_steps,
        coarse_seconds: wall_seconds - fine_seconds,
        fine_steps,
        fine_seconds,
        frames,
        wall_seconds,
        max_rise,
        header,
        coarse_header,
        layout,
        dispersion,
        truncated,
        warnings,
    })
}

/// The first harmonic a finished run recorded at every step, or, for a run from before it did,
/// one fitted to its frames over the statistics' window (a 13 s swell in frames 2 s apart is
/// sampled six or seven times a period, enough for its first harmonic).
fn run_harmonic(run: &waveio::Run, period: f64) -> Option<Vec<(f64, f64)>> {
    if let (Some(re), Some(im)) = (run.stat("harmonic_re"), run.stat("harmonic_im")) {
        return Some(
            re.iter()
                .zip(im)
                .map(|(&a, &b)| (f64::from(a), f64::from(b)))
                .collect(),
        );
    }
    let window = run.header.stats.as_ref()?;
    let mut harmonic = FirstHarmonic::new(period, run.header.nx * run.header.ny);
    for (k, &t) in run.header.times.iter().enumerate() {
        if t >= window.from_s - 1e-9 && t <= window.to_s + 1e-9 {
            let weights = harmonic.weights(t, 1.0);
            for (n, &eta) in run.frame(k).iter().enumerate() {
                harmonic.add(n, f64::from(eta), weights);
            }
        }
    }
    harmonic.amplitudes()
}

/// Work out a finished run's break line and breaker types again from what it saved, write them
/// into its `run.json`, and return them. Nothing is simulated: it reads the statistics, so it
/// takes a moment, and it brings a run written before the types existed up to date.
pub fn update_breaks(dir: &std::path::Path) -> Result<Vec<Option<BreakPoint>>, Error> {
    let mut out = waveio::Run::read(dir)?;
    let h = &out.header;
    let height: Vec<f64> = out
        .stat("wave_height")
        .ok_or_else(|| setup("this run has no wave height per wave: run it again"))?
        .iter()
        .map(|&v| f64::from(v))
        .collect();
    let path = dir.join(&h.bed);
    let bytes = std::fs::read(&path).map_err(|source| waveio::Error::Io {
        path: path.clone(),
        source,
    })?;
    let bed: Vec<f32> = bytes
        .as_chunks::<4>()
        .0
        .iter()
        .map(|b| f32::from_le_bytes(*b))
        .collect();
    if bed.len() != h.nx * h.ny {
        return Err(setup(format!(
            "{}: {} values, the run is {} by {}",
            path.display(),
            bed.len(),
            h.nx,
            h.ny
        )));
    }
    let number = |key: &str| h.waves.get(key).and_then(|v| v.as_f64());
    let tide = number("tide_m").unwrap_or(0.0);
    let period = number("wave_period_s").ok_or_else(|| setup("run.json has no wave period"))?;
    // Past the fine grid's relaxation zone, or past the wave-maker's own bump.
    let from = match number("zone_offshore_cells") {
        Some(z) => z as usize,
        None => (number("near_field_end_m").unwrap_or(0.0) / h.dx).ceil() as usize,
    };
    let harmonic = run_harmonic(&out, period);
    let points = break_points(
        &height,
        &bed,
        h.nx,
        h.ny,
        h.dx,
        from,
        tide,
        period,
        harmonic.as_deref(),
    );
    out.header.waves["break_line"] = serde_json::json!(points);
    let path = dir.join("run.json");
    let text = serde_json::to_string_pretty(&out.header).map_err(|source| waveio::Error::Json {
        path: path.clone(),
        source,
    })?;
    std::fs::write(&path, text + "\n").map_err(|source| waveio::Error::Io {
        path: path.clone(),
        source,
    })?;
    Ok(points)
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
    fn the_breaking_viscosity_switch_reaches_the_solver_and_only_then() {
        let bed = Bed {
            header: Bed::header_for("flat", 20, 10, 2.0, 2.0),
            elevation: vec![-3.0; 200],
        };
        let mut opts = RunOptions {
            bed: PathBuf::new(),
            out: PathBuf::new(),
            height: 0.2,
            period: 8.0,
            tide: 0.0,
            duration: None,
            frame_interval: 5.0,
            manning: 0.0,
            dispersive: true,
            breaking_viscosity: false,
            shallow_inside: None,
            nested: false,
            threads: 1,
            background: false,
            budget_seconds: None,
            max_wall_seconds: None,
            handoff: Vec::new(),
        };
        let viscosity = |opts: &RunOptions| {
            solver_for(&bed, 0.0, opts)
                .dispersion()
                .expect("dispersive")
                .breaking
                .viscosity
        };
        assert_eq!(viscosity(&opts), None);
        opts.breaking_viscosity = true;
        assert_eq!(viscosity(&opts), Some(EddyViscosity::default()));
    }

    #[test]
    fn water_that_is_no_longer_a_number_is_a_blow_up_at_its_cell_not_a_dry_domain() {
        let dir = std::env::temp_dir().join(format!("wavesim-unit-nan-{}", std::process::id()));
        let bed = Bed {
            header: Bed::header_for("flat", 20, 10, 2.0, 2.0),
            elevation: vec![-3.0; 200],
        };
        let opts = RunOptions {
            bed: dir.join("bed.json"),
            out: dir.clone(),
            height: 0.2,
            period: 8.0,
            tide: 0.0,
            duration: None,
            frame_interval: 5.0,
            manning: 0.0,
            dispersive: false,
            breaking_viscosity: false,
            shallow_inside: None,
            nested: false,
            threads: 1,
            background: false,
            budget_seconds: None,
            max_wall_seconds: None,
            handoff: Vec::new(),
        };
        let solver = solver_for(&bed, 0.0, &opts);
        let settings = serde_json::json!({"cropped_offshore_m": 100.0});
        let mut stage = Stage::new(bed, solver, &dir, settings, 0.0, 1e9, &opts).unwrap();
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

    fn plain_options() -> RunOptions {
        RunOptions {
            bed: PathBuf::new(),
            out: PathBuf::new(),
            height: 2.0,
            period: 13.0,
            tide: 0.0,
            duration: None,
            frame_interval: 5.0,
            manning: 0.0,
            dispersive: true,
            breaking_viscosity: false,
            shallow_inside: None,
            nested: true,
            threads: 1,
            background: false,
            budget_seconds: None,
            max_wall_seconds: None,
            handoff: Vec::new(),
        }
    }

    /// A break line on 2 m rows, the first two rows at x = 110 m and the next at 104 m, and
    /// nothing beyond y = 6 m.
    fn line() -> BreakLine {
        BreakLine {
            points: vec![(1.0, 110.0), (3.0, 110.0), (5.0, 104.0)],
            spacing: 2.0,
            from: PathBuf::from("earlier"),
        }
    }

    #[test]
    fn a_break_line_holds_each_row_from_its_break_point_shoreward_in_the_bed_files_frame() {
        // The fine grid of the earlier run: 2 m cells from x = 100 m, rows 2 m apart.
        let fine = wavecore::Grid::new(8, 4, 2.0, 2.0);
        let cells = line().shoreward(&fine, 100.0);
        let row = |j: usize| -> String {
            cells[j * 8..(j + 1) * 8]
                .iter()
                .map(|&c| if c { '#' } else { '.' })
                .collect()
        };
        // Cell centres at 101, 103, ..., 115 m: held from 111, the first at or beyond 110.
        assert_eq!(row(0), ".....###");
        assert_eq!(row(1), ".....###");
        assert_eq!(row(2), "..######");
        // y = 7 m is within 1.5 rows of the last point (5 m) and takes it.
        assert_eq!(row(3), "..######");
        // A coarse grid's rows, 4 m apart from y = 0, sit between the fine rows and take the
        // nearer; one that starts further out still holds from the same place.
        let coarse = wavecore::Grid::new(6, 3, 4.0, 4.0);
        let cells = line().shoreward(&coarse, 92.0);
        assert_eq!(&cells[0..6], &[false, false, false, false, true, true]);
        // y = 10 m is 5 m from the last point, more than 1.5 rows: not held at all.
        assert!(cells[12..18].iter().all(|&c| !c));
    }

    #[test]
    fn a_break_point_on_a_cell_centre_holds_that_cell() {
        let grid = wavecore::Grid::new(4, 1, 2.0, 2.0);
        let line = BreakLine {
            points: vec![(1.0, 5.0)],
            spacing: 2.0,
            from: PathBuf::new(),
        };
        assert_eq!(line.shoreward(&grid, 0.0), vec![false, false, true, true]);
    }

    #[test]
    fn shallow_water_inside_the_break_needs_the_dispersive_model_and_no_other_fix() {
        let mut opts = plain_options();
        opts.shallow_inside = Some(line());
        assert!(validate(&opts).is_ok());
        for change in [
            |o: &mut RunOptions| o.dispersive = false,
            |o: &mut RunOptions| o.breaking_viscosity = true,
            |o: &mut RunOptions| o.handoff = vec![HandoffLine { y: 3.0, depth: 2.0 }],
        ] {
            let mut o = opts.clone();
            change(&mut o);
            assert!(validate(&o).is_err());
        }
    }

    #[test]
    fn the_shallow_cells_reach_the_solver_in_the_crops_own_frame() {
        let bed = Bed {
            header: Bed::header_for("flat", 8, 4, 2.0, 2.0),
            elevation: vec![-3.0; 32],
        };
        let mut opts = plain_options();
        opts.shallow_inside = Some(line());
        // The same crop as the earlier run's fine grid: the solver holds what the line says,
        // which it shows as a dispersive model that, left at rest, stays at rest either way.
        let solver = solver_for(&bed, 100.0, &opts);
        assert!(solver.dispersion().is_some());
        let mut s = State::lake_at_rest(&bed.grid(), &solver.bed, 0.0);
        solver.step(&mut s, 0.1);
        assert!(s.max_abs_momentum(&bed.grid()) < 1e-12);
        assert!(model(&opts).contains("plain shallow water shoreward"));
    }

    /// A run folder with only a `run.json` whose `waves` are these.
    fn run_with(dir: &std::path::Path, waves: serde_json::Value) {
        std::fs::create_dir_all(dir).unwrap();
        let header = serde_json::json!({
            "format": "wavesim-run", "version": 1, "name": "earlier",
            "nx": 8, "ny": 3, "dx": 2.0, "dy": 2.0,
            "bed": "bed.f32", "frames": "frames.f32", "fields": ["eta"],
            "dtype": "float32", "layout": "row-major", "frame_count": 0, "times": [],
            "frame": {"crs": "", "origin_easting": 0.0, "origin_northing": 0.0, "x_bearing_deg": 0.0},
            "waves": waves,
        });
        std::fs::write(dir.join("run.json"), header.to_string()).unwrap();
    }

    #[test]
    fn a_break_line_is_read_from_a_run_of_the_same_swell_without_a_fix() {
        let dir =
            std::env::temp_dir().join(format!("wavesim-unit-breakline-{}", std::process::id()));
        let waves = |extra: serde_json::Value| {
            let mut w = serde_json::json!({
                "wave_height_m": 2.0, "wave_period_s": 13.0, "tide_m": 0.0,
                "cropped_offshore_m": 100.0, "breaking_viscosity": false,
                "break_line": [{"x_m": 9.0}, null, {"x_m": 5.0}],
            });
            for (k, v) in extra.as_object().unwrap() {
                w[k] = v.clone();
            }
            w
        };
        let opts = plain_options();

        run_with(&dir, waves(serde_json::json!({})));
        let line = BreakLine::from_run(&dir, &opts).unwrap();
        // Rows 0 and 2 broke, 9 m and 5 m into a crop starting 100 m into the bed file.
        assert_eq!(line.points, vec![(1.0, 109.0), (5.0, 105.0)]);
        assert_eq!(line.spacing, 2.0);

        for bad in [
            serde_json::json!({"wave_period_s": 14.0}),
            serde_json::json!({"tide_m": -1.2}),
            serde_json::json!({"breaking_viscosity": true}),
            serde_json::json!({"shallow_inside_from": "older"}),
            serde_json::json!({"break_line": [null, null, null]}),
        ] {
            run_with(&dir, waves(bad.clone()));
            assert!(BreakLine::from_run(&dir, &opts).is_err(), "{bad}");
        }
        let _ = std::fs::remove_dir_all(&dir);
    }
}
