//! `wavesim slice`: one wave breaking over a made-up seabed, seen side-on, computed by the slice
//! solver (`waveslice`) and written for the viewer's side view.
//!
//! The wave is a solitary wave, one hump on still water, a stand-in for one big wave of a set:
//! the published breaking computations use it because its height alone defines it. It starts
//! over flat water and runs onto one of a few seabeds, the same wave on each, so the difference
//! between how they break comes from the bed alone. The run ends when the lip lands.

use std::panic::{AssertUnwindSafe, catch_unwind};
use std::path::PathBuf;
use std::time::Instant;

use waveio::{Curl, Landing, SliceWriter};
use waveslice::{Solitary, Tank, Tube};

use crate::{Error, human};

const G: f64 = 9.81;
/// Steps timed before the run is estimated, and refused if it would take too long.
const CALIBRATION_STEPS: usize = 5;
/// How many more steps a run takes than its first steps' length and [`travel_time`] suggest, as
/// steps shorten while the wave shoals and its lip speeds up: measured on the steep case, 1083
/// steps where they suggested 347.
const SLOWDOWN: f64 = 3.1;

/// The made-up seabeds, all starting with fifteen depths of flat water for the wave to start
/// on, its crest seven and a half depths from the left wall.
#[derive(Clone, Debug, PartialEq)]
pub enum Case {
    /// A plane slope rising 1 in 22: the wave shoals for longer and breaks less hard. (1 in 30
    /// would take hours at this resolution: the slope is long, the nodes along it many, and the
    /// solve's cost grows with the cube of their number.)
    Gentle,
    /// A plane slope rising 1 in 15: Grilli et al.'s plunging case, tested in `waveslice`.
    Steep,
    /// A reef: a 1 in 10 ramp up onto a flat shelf 0.12 of the offshore depth deep, six depths
    /// long, so the wave breaks at the reef's edge and its lip lands on the shelf, far from the
    /// wall. (A first version, a 1 in 3 ledge onto a shelf 0.3 of the depth deep, broke nothing:
    /// no solitary wave breaks on a slope steeper than about 12 degrees (Grilli et al. 1997),
    /// and the wave, longer than the ledge, stepped up onto the shelf whole and only curled
    /// against the wall at its far end.)
    Reef,
    /// A made-up wave pool, or any seabed of straight ramps: see [`PoolBed`].
    Pool(PoolBed),
}

/// A made-up pool floor: from the flat water the wave starts on, one or more straight ramps,
/// each rising to a given depth, then a flat reef shelf to the wall. A pool's floor is designed,
/// not surveyed, so this is the seabed exactly; only the wave is a stand-in (a solitary wave for
/// the single wave a pool's wave-maker sends).
#[derive(Clone, Debug, PartialEq)]
pub struct PoolBed {
    /// The ramps from offshore inwards, each as how far it runs for each metre it rises (10 is a
    /// 1 in 10 slope) and the depth it rises to, m.
    pub ramps: Vec<(f64, f64)>,
    /// How long the flat shelf after the last ramp is, m; `None` for six offshore depths, as on
    /// the reef case, so the lip lands well short of the wall.
    pub shelf: Option<f64>,
}

impl PoolBed {
    /// Ramps written as `run:depth`, e.g. `["10:1.2", "4:0.9"]`: 1 in 10 up to 1.2 m deep, then
    /// 1 in 4 up to 0.9 m.
    pub fn parse(ramps: &[String], shelf: Option<f64>) -> Result<Self, Error> {
        let ramps = ramps
            .iter()
            .map(|r| {
                let bad = || {
                    Error::Setup(format!(
                        "--ramp {r}: write it as run:depth, e.g. 10:1.2 for a 1 in 10 slope up \
                         to 1.2 m deep"
                    ))
                };
                let (run, depth) = r.split_once(':').ok_or_else(bad)?;
                Ok((
                    run.trim().parse().map_err(|_| bad())?,
                    depth.trim().parse().map_err(|_| bad())?,
                ))
            })
            .collect::<Result<Vec<(f64, f64)>, Error>>()?;
        Ok(PoolBed { ramps, shelf })
    }

    /// Whether this floor makes sense under water `depth` deep offshore: at least one ramp, each
    /// rising (to a shallower depth than the one before, but still under water) at no steeper
    /// than 1 in 1, and a shelf of some length.
    pub fn check(&self, depth: f64) -> Result<(), Error> {
        if self.ramps.is_empty() {
            return Err(Error::Setup(
                "a pool needs at least one --ramp, e.g. --ramp 10:1.2".into(),
            ));
        }
        let mut above = depth;
        for &(run, to) in &self.ramps {
            if !(run.is_finite() && run >= 1.0) {
                return Err(Error::Setup(format!(
                    "a ramp running {run} m per metre it rises: it must be 1 (45 degrees) or more"
                )));
            }
            if !(to > 0.0 && to < above) {
                return Err(Error::Setup(format!(
                    "a ramp up to {to} m deep after water {above} m deep: each ramp must rise to \
                     a shallower depth, still above 0"
                )));
            }
            above = to;
        }
        if let Some(s) = self.shelf
            && !(s.is_finite() && s > 0.0)
        {
            return Err(Error::Setup(format!("a shelf {s} m long")));
        }
        Ok(())
    }

    /// A name for the floor, from its ramps: `pool-10to1.2-4to0.9`.
    pub fn label(&self) -> String {
        let ramps: Vec<String> = self
            .ramps
            .iter()
            .map(|(run, to)| format!("{run}to{to}"))
            .collect();
        format!("pool-{}", ramps.join("-"))
    }
}

impl Case {
    pub fn name(&self) -> String {
        match self {
            Case::Gentle => "gentle".into(),
            Case::Steep => "steep".into(),
            Case::Reef => "reef".into(),
            Case::Pool(bed) => bed.label(),
        }
    }

    /// The seabed as `(x, depth)` points, for water `depth` deep offshore.
    pub fn profile(&self, depth: f64) -> Vec<(f64, f64)> {
        let toe = 15.0 * depth;
        let mut p = vec![(0.0, depth), (toe, depth)];
        match self {
            Case::Gentle => p.push((toe + 22.0 * 0.95 * depth, 0.05 * depth)),
            // The steep beach flattens into a shelf 0.05 of the depth deep, three depths long,
            // before the wall: without it the lip lands a metre from the wall. The shelf changed
            // where it lands by 2 cm and nothing else, so the wall had not shaped it, but now
            // nothing is left to doubt. The gentle beach's lip lands 23 m short of its wall.
            Case::Steep => {
                let shallows = toe + 15.0 * 0.95 * depth;
                p.push((shallows, 0.05 * depth));
                p.push((shallows + 3.0 * depth, 0.05 * depth));
            }
            Case::Reef => {
                let edge = toe + 10.0 * 0.88 * depth;
                p.push((edge, 0.12 * depth));
                p.push((edge + 6.0 * depth, 0.12 * depth));
            }
            Case::Pool(bed) => {
                let (mut x, mut above) = (toe, depth);
                for &(run, to) in &bed.ramps {
                    x += run * (above - to);
                    p.push((x, to));
                    above = to;
                }
                p.push((x + bed.shelf.unwrap_or(6.0 * depth), above));
            }
        }
        p
    }
}

#[derive(Clone, Debug)]
pub struct SliceOptions {
    pub case: Case,
    /// Offshore water depth, m.
    pub depth: f64,
    /// The wave's height above still water, m.
    pub height: f64,
    /// Surface nodes no closer than this where the water is shallow, m.
    pub finest: f64,
    /// A frame every this many steps.
    pub frame_every: usize,
    pub out: PathBuf,
    /// Refuse a run estimated to take longer, and stop one that does, keeping what it has.
    pub max_wall_seconds: Option<f64>,
    /// Carry the wave with the main model until its crest is over water this deep, then hand
    /// it to the slice solver (see [`crate::handoff`]); `None` runs the slice solver all the way.
    pub handoff_depth: Option<f64>,
    /// A real line of seabed (a `wavesim-line` file) to break a swell on instead of `case`'s
    /// made-up one, with a swell `height` from crest to trough and `period` long; it needs
    /// `handoff_depth` or `handoff_file`.
    pub line: Option<PathBuf>,
    /// The swell's period, s: for a swell along the line alone, [`LINE_PERIOD`] if `None`; with
    /// `handoff_file`, the run's own, which this must match if given.
    pub period: Option<f64>,
    /// For `line`: the wave a 2D run saved (`wavesim run --handoff-y`), instead of bringing a
    /// swell in along the line alone, which cannot spread energy sideways as the reef does.
    pub handoff_file: Option<PathBuf>,
}

/// What a finished slice run found.
#[derive(Clone, Debug)]
pub struct SliceSummary {
    pub dir: PathBuf,
    pub ended: String,
    pub curl: Option<Curl>,
    pub landing: Option<Landing>,
    pub steps: usize,
    pub frames: usize,
    pub seconds: f64,
    pub estimate: f64,
}

/// The period of a swell brought in along a line alone when none is given, s.
pub const LINE_PERIOD: f64 = 14.0;

/// The period a slice on a real line works with: the run's for a saved wave (the period chosen
/// on the command line must agree with it), or the one chosen, or [`LINE_PERIOD`].
fn slice_period(saved: Option<&crate::handoff::Saved>, chosen: Option<f64>) -> Result<f64, Error> {
    let Some(s) = saved else {
        return Ok(chosen.unwrap_or(LINE_PERIOD));
    };
    match (s.period, chosen) {
        (Some(run), Some(asked)) if (run - asked).abs() > 1e-9 => Err(Error::Setup(format!(
            "the saved wave is from a {run} s swell, not {asked} s; leave out --period, or give \
             the run's"
        ))),
        (Some(run), _) => Ok(run),
        (None, Some(asked)) => Ok(asked),
        (None, None) => Err(Error::Setup(
            "the saved wave does not say its swell's period, and there is no run.json beside it \
             that does; give --period"
                .into(),
        )),
    }
}

/// The depth of `profile` at `x`, straight between its points.
fn depth_at(profile: &[(f64, f64)], x: f64) -> f64 {
    let k = profile
        .partition_point(|p| p.0 <= x)
        .clamp(1, profile.len() - 1);
    let (a, b) = (profile[k - 1], profile[k]);
    a.1 + (b.1 - a.1) * ((x - a.0) / (b.0 - a.0)).clamp(0.0, 1.0)
}

/// Seconds for a wave `height` high to travel from `from` at the long wave speed
/// `sqrt(g (d + height))` to where the water is half as deep as the wave is high, about where
/// these waves break, or to the end of `profile`.
fn travel_time(profile: &[(f64, f64)], from: f64, height: f64) -> f64 {
    let end = profile[profile.len() - 1].0;
    let n = 1000;
    let dx = (end - from) / n as f64;
    (0..n)
        .map(|k| from + (k as f64 + 0.5) * dx)
        .take_while(|&x| depth_at(profile, x) > 0.5 * height)
        .map(|x| dx / (G * (depth_at(profile, x) + height)).sqrt())
        .sum()
}

/// The slice solver's tank after the main model has carried `wave` over `profile` until its
/// crest is over water `depth` deep: the water from seven and a half offshore depths behind the
/// crest to the shore, the profile cut there, and what the hand-off was, for the header.
fn handed(
    opts: &SliceOptions,
    wave: &Solitary,
    profile: Vec<(f64, f64)>,
    depth: f64,
) -> Result<Handed, Error> {
    let end = profile[profile.len() - 1].0;
    let still = |x: f64| depth_at(&profile, x);
    let c = wave.speed();
    // The main model's cells half the slice's finest node spacing.
    let cell = 0.5 * opts.finest;
    let approach = crate::handoff::approach(
        end,
        cell,
        &still,
        &|x| wave.eta(x),
        &|x| c * wave.eta(x) / (still(x) + wave.eta(x)),
        depth,
    )?;
    let start = (approach.crest - 7.5 * opts.depth).max(0.0);
    let mut cut = vec![(start, still(start))];
    cut.extend(profile.iter().copied().filter(|p| p.0 > start + 1e-9));
    let mut tank = Tank::shaped(
        G,
        &cut,
        opts.finest,
        0.1 * opts.depth,
        &|x| approach.eta_at(x),
        &|xs| approach.potential(xs, &still),
    );
    tank.time = approach.time;
    let record = serde_json::json!({
        "depth": depth,
        "time": approach.time,
        "crest": approach.crest,
        "start": start,
        "cell": cell,
        "approach_steps": approach.steps,
    });
    Ok(Handed {
        tank,
        profile: cut,
        record,
    })
}

/// A `wavesim-line` file, as `tools/fetch_line.py` writes it.
#[derive(serde::Deserialize)]
struct LineFile {
    name: String,
    x: Vec<f64>,
    z: Vec<Option<f64>>,
    z_bed: Vec<f64>,
}

impl LineFile {
    /// At least two points, one `z` and one `z_bed` for each, along an increasing `x`: what the
    /// slice's interpolation assumes, which would otherwise panic or read the wrong points.
    fn check(&self) -> Result<(), String> {
        let n = self.x.len();
        if n < 2 {
            return Err(format!("{n} points, a line needs at least two"));
        }
        if self.z.len() != n || self.z_bed.len() != n {
            return Err(format!(
                "{n} x, {} z and {} z_bed: one of each per point",
                self.z.len(),
                self.z_bed.len()
            ));
        }
        if !self.x.windows(2).all(|w| w[1] > w[0]) {
            return Err("x must increase from point to point".into());
        }
        Ok(())
    }
}

/// The slice solver's tank for one wave of a swell on a real line: the main model brings the
/// swell in along the whole line (the fine data where it has any, the bed file's where not)
/// until a crest passes the last point `depth` deep, and that one wave is handed over (see
/// [`crate::handoff::Approach::single_wave`]) to a slice from a little behind it to a wall where
/// the water is half a metre deep, or two wavelengths ahead if that is nearer.
/// Where the wave on a real line comes from.
enum Source {
    /// A 2D run's saved wave: the sea as the reef shapes it, refraction and all.
    Run(PathBuf),
    /// A swell brought in along the line alone by the main model, handed over at this depth.
    /// The line cannot spread energy sideways: on the Pipeline line at y = 511.5 m the crest
    /// it hands over at 9 m is three times as high as the 2D run's there.
    Line(f64),
}

fn line_tank(opts: &SliceOptions, path: &std::path::Path, source: Source) -> Result<Handed, Error> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| Error::Setup(format!("{}: {e}", path.display())))?;
    let line: LineFile = serde_json::from_str(&text)
        .map_err(|e| Error::Setup(format!("{}: not a wavesim-line: {e}", path.display())))?;
    if let Err(why) = line.check() {
        return Err(Error::Setup(format!(
            "{}: not a wavesim-line: {why}",
            path.display()
        )));
    }
    // A 2D run's saved wave, first: its surface and bed are relative to still water at the run's
    // tide, so the line, relative to mean sea level, is lowered by that tide to sit under it.
    let saved = match &source {
        Source::Run(file) => Some(crate::handoff::Approach::read(file)?),
        Source::Line(_) => None,
    };
    let tide = saved.as_ref().map_or(0.0, |s| s.tide);
    let period = slice_period(saved.as_ref(), opts.period)?;
    let points: Vec<(f64, f64)> = line
        .x
        .iter()
        .zip(line.z.iter().zip(&line.z_bed))
        .map(|(&x, (z, &bed))| (x, z.unwrap_or(bed) - tide))
        .collect();
    let still = |x: f64| -> f64 {
        let k = points
            .partition_point(|p| p.0 <= x)
            .clamp(1, points.len() - 1);
        let (a, b) = (points[k - 1], points[k]);
        -(a.1 + (b.1 - a.1) * ((x - a.0) / (b.0 - a.0)).clamp(0.0, 1.0))
    };
    // The main model's cells: 2 m is about 60 to a wavelength of a 14 s swell on the reef.
    let cell = 2.0;
    let (approach, depth, from, swell_height) = match (&source, saved) {
        (Source::Run(file), Some(s)) => {
            if let Some(x) = s.broke_seaward_at {
                return Err(Error::Setup(format!(
                    "the 2D run's waves broke at x = {x:.0} m, seaward of where this one was saved \
                     (crest at {:.0} m), so it had already broken once: a slice would start from \
                     a broken wave",
                    s.approach.crest
                )));
            }
            (s.approach, s.depth, file.display().to_string(), s.height)
        }
        (Source::Line(depth), _) => (
            crate::handoff::swell(&points, cell, opts.height, period, *depth)?,
            *depth,
            "the line alone".to_string(),
            Some(opts.height),
        ),
        (Source::Run(_), None) => unreachable!("a saved wave was read above"),
    };
    let eta_ratio = approach.eta_ratio(&still);
    // A 2D run's wave must be handed over before the run's breaking switch has begun to act on
    // its crest, which it does once the crest is 0.30 of the total depth beneath it: past that
    // the run has turned its dispersion down, and the slice would start from a wave already
    // part broken. On Pipeline at y = 421.5 m a 2.5 m, 16 s swell handed over with its crest
    // at 0.37 closed a tube 2.6 m tall, four times the tube from a hand-off 1 m deeper.
    // (A swell brought in along the line alone has the switch off, so it is not refused.)
    let onset = wavecore::Breaking::default().eta_ratio.0;
    if matches!(source, Source::Run(_)) && eta_ratio / (1.0 + eta_ratio) > onset {
        return Err(Error::Setup(format!(
            "the saved crest is {:.2} of the total depth beneath it, past the {onset:.2} where \
             the 2D run's breaking switch starts to act, so the wave was already part broken \
             when saved; hand off at a deeper --handoff-depth",
            eta_ratio / (1.0 + eta_ratio)
        )));
    }
    let omega = std::f64::consts::TAU / period;
    let wavelength =
        std::f64::consts::TAU / wavecore::linear_wave(omega, still(approach.crest), true).k;
    let taper = 0.15 * wavelength;
    let (wave, behind, ahead) = approach.single_wave(wavelength, taper);
    let start = behind - taper - 10.0;
    // The saved line must reach back past the trough behind the wave and its taper: a 2D run
    // saves only its fine grid, and a hand-off point too close to where that starts leaves the
    // trough outside it, where the lowest point found would only be the edge of the data.
    let first = wave.x[0];
    let spacing = wave.x[1] - wave.x[0];
    if start < first || behind - first < 2.0 * spacing {
        return Err(Error::Setup(format!(
            "the saved line starts at x = {first:.0} m, but the slice must begin at {start:.0} m to \
             hold the trough behind the wave (at {behind:.0} m) and its taper; hand off further \
             shoreward (a shallower --handoff-depth), or on a line whose hand-off point lies \
             deeper inside the run's fine grid"
        )));
    }
    // The wall at the shallow end: where the water is half a metre deep, or two wavelengths
    // ahead of the handed crest if that is nearer. Every metre of shallow water costs nodes at
    // the finest spacing, but one wavelength was too short: on the Pipeline line at y = 511.5 m
    // the wave broke on the edge of the reef flat and its lip landed 2 m from a wall there. A
    // lip that lands near the wall anyway is reported as shaped by it.
    let shallow = points
        .iter()
        .find(|p| p.0 > approach.crest && -p.1 < 0.5)
        .map(|p| p.0)
        .ok_or_else(|| Error::Setup("the line never reaches water shallower than 0.5 m".into()))?;
    let wall = shallow.min(approach.crest + 2.0 * wavelength);
    let raw: Vec<(f64, f64)> = std::iter::once((start, still(start)))
        .chain(
            points
                .iter()
                .filter(|p| p.0 > start && p.0 < wall)
                .map(|p| (p.0, -p.1)),
        )
        .chain(std::iter::once((wall, still(wall))))
        .collect();
    let cut = simplify(&raw, 0.1);
    let mut tank = Tank::shaped(
        G,
        &cut,
        opts.finest,
        0.1 * cut[0].1,
        &|x| wave.eta_at(x),
        &|xs| wave.potential(xs, &still),
    );
    tank.time = wave.time;
    let record = serde_json::json!({
        "line": line.name,
        "from": from,
        "swell_height": swell_height,
        "swell_period": period,
        "tide": tide,
        "depth": depth,
        "time": wave.time,
        "crest": wave.crest,
        "crest_over_depth": eta_ratio,
        "trough_behind": behind,
        "trough_ahead": ahead,
        "wavelength": wavelength,
        "start": start,
        "cell": cell,
        "approach_steps": wave.steps,
        "bed_points": cut.len(),
    });
    Ok(Handed {
        tank,
        profile: cut,
        record,
    })
}

/// The points of `p` that keep it within `tolerance` of the original (Ramer-Douglas-Peucker),
/// first and last kept: a metre-by-metre line of lidar comes down to the points that shape it.
fn simplify(p: &[(f64, f64)], tolerance: f64) -> Vec<(f64, f64)> {
    let mut keep = vec![false; p.len()];
    keep[0] = true;
    keep[p.len() - 1] = true;
    let mut spans = vec![(0, p.len() - 1)];
    while let Some((a, b)) = spans.pop() {
        let (pa, pb) = (p[a], p[b]);
        let off = |q: (f64, f64)| {
            let t = (q.0 - pa.0) / (pb.0 - pa.0);
            (q.1 - (pa.1 + t * (pb.1 - pa.1))).abs()
        };
        if let Some((k, d)) = (a + 1..b)
            .map(|k| (k, off(p[k])))
            .max_by(|x, y| x.1.total_cmp(&y.1))
            && d > tolerance
        {
            keep[k] = true;
            spans.push((a, k));
            spans.push((k, b));
        }
    }
    p.iter()
        .zip(keep)
        .filter(|(_, k)| *k)
        .map(|(q, _)| *q)
        .collect()
}

/// A tank after the hand-off, its cut profile, and the hand-off's record for the header.
struct Handed {
    tank: Tank,
    profile: Vec<(f64, f64)>,
    record: serde_json::Value,
}

/// Run one wave until its lip lands, it reaches the shallow wall, its lip stays in the air too
/// long to be falling, the time limit passes, or the computation fails, writing frames as it goes. A run its first steps say would take longer
/// than the limit is refused before anything is written.
pub fn run_slice(opts: &SliceOptions) -> Result<SliceSummary, Error> {
    if let (None, Case::Pool(bed)) = (&opts.line, &opts.case) {
        bed.check(opts.depth)?;
    }
    let profile = opts.case.profile(opts.depth);
    if opts.line.is_none() && (opts.height <= 0.0 || opts.height > 0.6 * opts.depth) {
        return Err(Error::Setup(format!(
            "a wave {} m high in {} m of water: a solitary wave can be up to about 0.6 of the \
             depth",
            opts.height, opts.depth
        )));
    }
    let crest = 7.5 * opts.depth;
    let wave = Solitary {
        g: G,
        depth: opts.depth,
        height: opts.height,
        crest,
    };
    let (mut tank, profile, handoff) = match (&opts.line, opts.handoff_depth) {
        (Some(path), depth) => {
            let source = match (&opts.handoff_file, depth) {
                (Some(file), _) => Source::Run(file.clone()),
                (None, Some(depth)) => Source::Line(depth),
                (None, None) => {
                    return Err(Error::Setup(
                        "a real line needs --handoff-file (a wave saved by `wavesim run \
                         --handoff-y`) or --handoff-depth (a swell brought in along the line \
                         alone)"
                            .into(),
                    ));
                }
            };
            let h = line_tank(opts, path, source)?;
            (h.tank, h.profile, h.record)
        }
        (None, None) => (
            Tank::over(&wave, &profile, opts.finest),
            profile,
            serde_json::Value::Null,
        ),
        (None, Some(depth)) => {
            let h = handed(opts, &wave, profile, depth)?;
            (h.tank, h.profile, h.record)
        }
    };
    let speeds = |t: &Tank| -> Vec<f64> { t.velocity().iter().map(|v| v.0.hypot(v.1)).collect() };
    let start = (tank.surface.clone(), speeds(&tank));
    let start_time = tank.time;

    // Time the first steps and refuse a run that would go over its limit.
    let clock = Instant::now();
    for _ in 0..CALIBRATION_STEPS {
        tank.march();
    }
    let per_step = clock.elapsed().as_secs_f64() / CALIBRATION_STEPS as f64;
    let mean_dt = (tank.time - start_time) / CALIBRATION_STEPS as f64;
    let from = start
        .0
        .iter()
        .copied()
        .fold((0.0, f64::MIN), |a, p| if p.1 > a.1 { p } else { a });
    let steps = travel_time(&profile, from.0, opts.height) / mean_dt * SLOWDOWN;
    let estimate = steps * per_step;
    if let Some(limit) = opts.max_wall_seconds
        && estimate > limit
    {
        return Err(Error::Setup(format!(
            "this slice would take about {}, more than its limit of {}; allow it with a larger \
             --max-minutes, or space the surface nodes further apart with a larger --finest",
            human(estimate),
            human(limit)
        )));
    }

    let settings = match &opts.line {
        // A real line: the wave is one of a swell, its height and depth the swell's and the
        // line's, recorded with the hand-off.
        Some(_) => serde_json::json!({
            "case": "line",
            "depth": profile[0].1,
            "g": G,
            "finest": opts.finest,
            "profile": profile,
            "wave": "swell",
            "handoff": handoff,
        }),
        None => serde_json::json!({
            "case": opts.case.name(),
            "depth": opts.depth,
            "height": opts.height,
            "crest": crest,
            "g": G,
            "finest": opts.finest,
            "profile": profile,
            "wave": "solitary",
            "handoff": handoff,
        }),
    };
    let mut out = SliceWriter::create(&opts.out, &tank.bed, tank.surface.len(), settings)?;
    out.write_frame(start_time, &start.0, &start.1)?;
    let (mut curl, mut landing) = (None, None);
    let ended = loop {
        if let Some((i, j)) = tank.landing() {
            let s = &tank.surface;
            let (x, z) = (0.5 * (s[i].0 + s[j].0), 0.5 * (s[i].1 + s[j].1));
            // Outside the solver's catch_unwind below, so a panic here would lose the header.
            let Some(tube) = tank.tube() else {
                break "failed: the lip landed but closed no tube".to_string();
            };
            landing = Some(Landing {
                time: tank.time,
                x,
                z,
                throw: curl.map_or(0.0, |c: Curl| x - c.x),
                tube_area: tube.area,
                tube_width: tube.width,
                tube_height: tube.height,
                tube_length: Some(tube.length),
                tube_breadth: Some(tube.breadth),
                tube_tilt: Some(tube.tilt),
                vortex_ratio: Some(tube.vortex_ratio()),
            });
            out.write_frame(tank.time, &tank.surface, &speeds(&tank))?;
            // A lip that lands against the wall at the shallow end was shaped by the wall.
            let wall = profile[profile.len() - 1].0;
            if x > wall - 2.0 * opts.height {
                break "landed against the wall, which shaped it: not a clean break".to_string();
            }
            break "landed".to_string();
        }
        // The wave has reached the shallow wall when the water there has risen by half its
        // height; it breaks well before that if it breaks at all.
        if tank.surface[tank.surface.len() - 1].1 > 0.5 * opts.height {
            break "wall".to_string();
        }
        if tank.tangled() {
            break "failed: neighbouring surface nodes crossed".to_string();
        }
        // A lip falls no further than from the crest to the seabed, so it lands within about the
        // time a stone dropped from the crest takes to reach the bed: on every slice that landed,
        // within 2.3 times it. One still in the air at three times it is no longer falling, and
        // only shortens its steps until its nodes cross: on Pipeline 511.5 that went on for 12 s
        // of the wave's time, for no landing, and stopping here cut the run from 19.5 minutes to 9.
        if let Some(c) = curl
            && tank.time - c.time > 3.0 * (2.0 * (c.crest + c.depth) / G).sqrt()
        {
            break "no landing: the lip was still in the air three times as long after it curled \
                   as a fall from the crest to the seabed takes"
                .to_string();
        }
        if let Some(limit) = opts.max_wall_seconds
            && clock.elapsed().as_secs_f64() > limit
        {
            break "time limit".to_string();
        }
        if catch_unwind(AssertUnwindSafe(|| tank.march())).is_err() {
            break "failed: the solver could not solve".to_string();
        }
        if !tank
            .surface
            .iter()
            .all(|p| p.0.is_finite() && p.1.is_finite())
        {
            break "failed: the surface is no longer finite".to_string();
        }
        let first_curl = curl.is_none() && tank.overturned();
        if first_curl {
            let s = &tank.surface;
            let i = (0..s.len() - 1)
                .find(|&i| s[i + 1].0 < s[i].0)
                .expect("overturned");
            let top = s.iter().map(|p| p.1).fold(f64::MIN, f64::max);
            curl = Some(Curl {
                time: tank.time,
                x: s[i].0,
                crest: top,
                depth: depth_at(&profile, s[i].0),
            });
        }
        if first_curl || tank.steps.is_multiple_of(opts.frame_every) {
            out.write_frame(tank.time, &tank.surface, &speeds(&tank))?;
        }
    };
    let frames = out.frame_count();
    let dir = out.finish(&ended, curl, landing)?;
    Ok(SliceSummary {
        dir: dir.parent().map(PathBuf::from).unwrap_or_default(),
        ended,
        curl,
        landing,
        steps: tank.steps,
        frames,
        seconds: clock.elapsed().as_secs_f64(),
        estimate,
    })
}

/// The tube a finished slice's lip closed, measured again from its last frame, which is the
/// moment the lip landed: for slices written before the tube's ellipse was recorded. `None` if
/// the lip never landed. The frames are single precision, so the box and area come back within a
/// hair of the header's.
pub fn landed_tube(slice: &waveio::Slice) -> Result<Option<Tube>, Error> {
    let h = &slice.header;
    if h.landing.is_none() {
        return Ok(None);
    }
    let odd = |n: usize| n >= 3 && n % 2 == 1;
    if h.frame_count == 0 || !odd(h.bed.len()) || !odd(h.nodes) || h.nodes < 5 {
        return Err(Error::Setup(format!(
            "slice {} has a landing but not the frames or bed a tank needs",
            h.name
        )));
    }
    let last = h.frame_count - 1;
    let (xs, zs) = (slice.field(last, 0), slice.field(last, 1));
    let mut surface: Vec<(f64, f64)> = xs
        .iter()
        .zip(zs)
        .map(|(&x, &z)| (x as f64, z as f64))
        .collect();
    // The walls' positions survive single precision only approximately.
    surface[0].0 = h.bed[0][0];
    surface[h.nodes - 1].0 = h.bed[h.bed.len() - 1][0];
    let g = h.wave.get("g").and_then(|v| v.as_f64()).unwrap_or(G);
    let bed = h.bed.iter().map(|p| (p[0], p[1])).collect();
    let tank = Tank::new(g, bed, 3, surface, vec![0.0; h.nodes]);
    tank.tube().map(Some).ok_or_else(|| {
        Error::Setup(format!(
            "slice {} says its lip landed, but its last frame shows no landing",
            h.name
        ))
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// What a saved wave's file says about the run it came from, what is beside it, and the
    /// period asked for on the command line.
    struct Recorded {
        tide: Option<f64>,
        period: Option<f64>,
        /// A `run.json` written beside the file, as a run's directory has.
        run_json: Option<serde_json::Value>,
        asked: Option<f64>,
    }

    /// A current file: a 16 s swell at mean sea level, no `--period`.
    const CURRENT: Recorded = Recorded {
        tide: Some(0.0),
        period: Some(16.0),
        run_json: None,
        asked: None,
    };

    /// A slice of a 16 s swell from a saved wave on a plane beach rising 1 in 40 (5 m deep at
    /// mean sea level under the crest), its crest `crest` m above the run's still water, the
    /// run's waves having broken at `broke` if they did; refused at once by a limit of no time at
    /// all if nothing refuses it first.
    fn slice_of_saved_wave(name: &str, crest: f64, broke: Option<f64>, rec: Recorded) -> String {
        let dir = std::env::temp_dir().join(format!("wavesim-slice-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let x: Vec<f64> = (0..=400).map(f64::from).collect();
        let depth = |x: f64| 10.0 - x / 40.0;
        let z: Vec<f64> = x.iter().map(|&x| -depth(x)).collect();
        let line = dir.join("line.json");
        let doc = serde_json::json!({ "name": "plane", "x": x, "z": z, "z_bed": z });
        std::fs::write(&line, doc.to_string()).unwrap();
        let wavelength = 107.0;
        let eta: Vec<f64> = x
            .iter()
            .map(|&x| crest * (std::f64::consts::TAU * (x - 200.0) / wavelength).cos())
            .collect();
        let ubar: Vec<f64> = x
            .iter()
            .zip(&eta)
            .map(|(&x, &e)| {
                if depth(x) > 0.0 {
                    (G / depth(x)).sqrt() * e
                } else {
                    0.0
                }
            })
            .collect();
        let saved = dir.join("handoff.json");
        let mut doc = serde_json::json!({
            "format": "wavesim-handoff", "depth": 5.0, "time": 300.0, "crest": 200.0,
            "x": x, "eta": eta, "ubar": ubar, "broke_seaward_at": broke,
        });
        if let Some(tide) = rec.tide {
            doc["tide_m"] = serde_json::json!(tide);
        }
        if let Some(period) = rec.period {
            doc["wave_period_s"] = serde_json::json!(period);
        }
        std::fs::write(&saved, doc.to_string()).unwrap();
        if let Some(run) = &rec.run_json {
            std::fs::write(dir.join("run.json"), run.to_string()).unwrap();
        }
        let opts = SliceOptions {
            case: Case::Steep,
            depth: 10.0,
            height: 2.5,
            finest: 0.6,
            frame_every: 4,
            out: dir.join("slice"),
            max_wall_seconds: Some(0.0),
            handoff_depth: None,
            line: Some(line),
            period: rec.asked,
            handoff_file: Some(saved),
        };
        let e = run_slice(&opts).unwrap_err().to_string();
        let _ = std::fs::remove_dir_all(&dir);
        e
    }

    #[test]
    fn a_finished_slice_s_tube_is_measured_again_from_its_last_frame() {
        let dir = std::env::temp_dir().join(format!("wavesim-landed-tube-{}", std::process::id()));
        // Flat water with a tilted ellipse drawn into it, closing back onto the water ahead.
        let mut surface: Vec<(f64, f64)> = (0..=20).map(|k| (0.1 * k as f64, 0.0)).collect();
        let (p, q, tilt) = (0.6f64, 0.3f64, 30f64.to_radians());
        let (cx, cz) = (2.0 + p * tilt.cos(), p * tilt.sin());
        for k in 1..120 {
            let t = std::f64::consts::PI + std::f64::consts::TAU * k as f64 / 120.0;
            let (u, v) = (p * t.cos(), q * t.sin());
            surface.push((
                cx + u * tilt.cos() - v * tilt.sin(),
                cz + u * tilt.sin() + v * tilt.cos(),
            ));
        }
        surface.extend((0..=20).map(|k| (2.05 + 0.1 * k as f64, -0.005)));
        if surface.len().is_multiple_of(2) {
            surface.push((4.15, -0.005));
        }
        let end = surface[surface.len() - 1].0;
        let bed = [(0.0, -1.0), (end / 2.0, -1.0), (end, -1.0)];
        let speeds = vec![0.0; surface.len()];
        let mut w = SliceWriter::create(&dir, &bed, surface.len(), serde_json::json!({})).unwrap();
        w.write_frame(0.0, &surface, &speeds).unwrap();
        let landing = Landing {
            time: 0.0,
            x: 2.0,
            z: 0.0,
            throw: 0.0,
            tube_area: 0.0,
            tube_width: 0.0,
            tube_height: 0.0,
            tube_length: None,
            tube_breadth: None,
            tube_tilt: None,
            vortex_ratio: None,
        };
        w.finish("landed", None, Some(landing)).unwrap();
        let slice = waveio::Slice::read(&dir).unwrap();
        let t = landed_tube(&slice).unwrap().expect("the lip landed");
        // The landing cuts the loop a little short of the drawn ellipse, near where it begins.
        assert!((t.vortex_ratio() - 2.0).abs() < 0.1, "{t:?}");
        assert!((t.tilt - 30.0).abs() < 6.0, "{t:?}");

        // A slice whose lip never landed has no tube.
        let mut w = SliceWriter::create(&dir, &bed, surface.len(), serde_json::json!({})).unwrap();
        w.write_frame(0.0, &surface, &speeds).unwrap();
        w.finish("wall", None, None).unwrap();
        assert!(
            landed_tube(&waveio::Slice::read(&dir).unwrap())
                .unwrap()
                .is_none()
        );
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn a_wave_saved_after_the_breaking_switch_began_on_it_is_refused() {
        // 3 m over 5 m is 0.375 of the total depth; 1 m is 0.17, refused only by the time limit.
        let e = slice_of_saved_wave("broken", 3.0, None, CURRENT);
        assert!(e.contains("part broken"), "{e}");
        let e = slice_of_saved_wave("whole", 1.0, None, CURRENT);
        assert!(e.contains("more than its limit"), "{e}");
    }

    #[test]
    fn a_pool_floor_is_its_ramps_then_a_shelf() {
        let ramps = ["10:1.2".to_string(), " 4 : 0.9 ".to_string()];
        let bed = PoolBed::parse(&ramps, None).unwrap();
        assert_eq!(bed.ramps, vec![(10.0, 1.2), (4.0, 0.9)]);
        assert_eq!(bed.label(), "pool-10to1.2-4to0.9");
        bed.check(3.0).unwrap();
        let p = Case::Pool(bed.clone()).profile(3.0);
        // 45 m of flat water, 18 m of 1 in 10 up to 1.2 m, 1.2 m of 1 in 4 up to 0.9 m, then
        // six depths of shelf.
        let want = [
            (0.0, 3.0),
            (45.0, 3.0),
            (63.0, 1.2),
            (64.2, 0.9),
            (82.2, 0.9),
        ];
        assert_eq!(p.len(), want.len());
        for (got, want) in p.iter().zip(want) {
            assert!(
                (got.0 - want.0).abs() < 1e-9 && (got.1 - want.1).abs() < 1e-12,
                "{p:?}"
            );
        }
        // One ramp to 0.12 of the depth is the reef case.
        let reef = PoolBed::parse(&["10:0.96".to_string()], None).unwrap();
        let (a, b) = (Case::Pool(reef).profile(8.0), Case::Reef.profile(8.0));
        assert!(
            a.iter()
                .zip(&b)
                .all(|(p, q)| (p.0 - q.0).abs() < 1e-9 && p.1 == q.1),
            "{a:?}"
        );
        let short = PoolBed {
            shelf: Some(5.0),
            ..bed
        };
        assert!((Case::Pool(short).profile(3.0)[4].0 - 69.2).abs() < 1e-9);
    }

    #[test]
    fn a_pool_floor_that_cannot_be_is_refused_with_a_reason() {
        let parse =
            |r: &[&str]| PoolBed::parse(&r.iter().map(|s| s.to_string()).collect::<Vec<_>>(), None);
        for bad in ["10", "10:x", "1.2"] {
            let e = parse(&[bad]).unwrap_err().to_string();
            assert!(e.contains("run:depth"), "{bad}: {e}");
        }
        let refused =
            |r: &[&str], depth: f64| parse(r).unwrap().check(depth).unwrap_err().to_string();
        assert!(refused(&[], 3.0).contains("at least one"));
        assert!(refused(&["10:3.5"], 3.0).contains("shallower"));
        assert!(refused(&["10:1.2", "4:1.5"], 3.0).contains("shallower"));
        assert!(refused(&["10:0"], 3.0).contains("above 0"));
        assert!(refused(&["0.5:1.2"], 3.0).contains("45 degrees"));
        let no_shelf = PoolBed {
            shelf: Some(0.0),
            ..parse(&["10:1.2"]).unwrap()
        };
        assert!(
            no_shelf
                .check(3.0)
                .unwrap_err()
                .to_string()
                .contains("shelf")
        );
    }

    #[test]
    fn a_line_with_too_few_points_mismatched_fields_or_x_out_of_order_is_refused() {
        let line = |x: Vec<f64>, z: usize| LineFile {
            name: "test".into(),
            z: vec![None; z],
            z_bed: vec![-1.0; x.len()],
            x,
        };
        assert_eq!(line(vec![0.0, 1.0, 2.0], 3).check(), Ok(()));
        assert!(
            line(vec![0.0], 1)
                .check()
                .unwrap_err()
                .contains("at least two")
        );
        assert!(
            line(vec![0.0, 1.0], 3)
                .check()
                .unwrap_err()
                .contains("one of each")
        );
        assert!(
            line(vec![0.0, 2.0, 1.0], 3)
                .check()
                .unwrap_err()
                .contains("increase")
        );
        assert!(
            line(vec![0.0, 0.0], 2)
                .check()
                .unwrap_err()
                .contains("increase")
        );
    }

    #[test]
    fn a_wave_saved_behind_where_the_run_broke_is_refused() {
        // Low again, as a re-formed wave is, so only where the run broke tells.
        let e = slice_of_saved_wave("reformed", 1.0, Some(150.0), CURRENT);
        assert!(e.contains("already broken once"), "{e}");
    }

    #[test]
    fn a_saved_wave_goes_over_the_water_of_the_tide_it_was_saved_at() {
        // A crest 2 m up where the beach is 5 m deep at mean sea level: 0.29 of the total depth,
        // under the 0.30 where the run's switch starts. Saved at a tide 1 m below mean sea level,
        // the water there was 4 m deep and the crest 0.33 of it: part broken, and refused. Before
        // the slice read the tide it put the wave over 5 m and took it.
        let at = |tide: f64| Recorded {
            tide: Some(tide),
            ..CURRENT
        };
        let e = slice_of_saved_wave("tide0", 2.0, None, at(0.0));
        assert!(e.contains("more than its limit"), "{e}");
        let e = slice_of_saved_wave("tide-1", 2.0, None, at(-1.0));
        assert!(e.contains("is 0.33 of the total depth"), "{e}");
        // A file from before runs recorded the tide takes it from the run.json beside it...
        let older = Recorded {
            tide: None,
            period: None,
            run_json: Some(
                serde_json::json!({ "waves": { "tide_m": -1.0, "wave_period_s": 16.0 } }),
            ),
            asked: None,
        };
        let e = slice_of_saved_wave("older", 2.0, None, older);
        assert!(e.contains("is 0.33 of the total depth"), "{e}");
        // ...and with nothing to say what tide it was, it is refused.
        let unknown = Recorded {
            tide: None,
            ..CURRENT
        };
        let e = slice_of_saved_wave("unknown", 1.0, None, unknown);
        assert!(e.contains("at what tide"), "{e}");
    }

    #[test]
    fn a_saved_wave_keeps_its_own_period() {
        // The run's period stands; one asked for that differs is an error, not a quiet override.
        let e = slice_of_saved_wave(
            "period14",
            1.0,
            None,
            Recorded {
                asked: Some(14.0),
                ..CURRENT
            },
        );
        assert!(e.contains("a 16 s swell, not 14 s"), "{e}");
        let same = Recorded {
            asked: Some(16.0),
            ..CURRENT
        };
        let e = slice_of_saved_wave("period16", 1.0, None, same);
        assert!(e.contains("more than its limit"), "{e}");
        // A file that does not say, with nothing beside it, needs --period.
        let silent = Recorded {
            period: None,
            ..CURRENT
        };
        let e = slice_of_saved_wave("silent", 1.0, None, silent);
        assert!(e.contains("give --period"), "{e}");
        let told = Recorded {
            period: None,
            asked: Some(16.0),
            ..CURRENT
        };
        let e = slice_of_saved_wave("told", 1.0, None, told);
        assert!(e.contains("more than its limit"), "{e}");
    }

    #[test]
    fn a_wave_saved_at_a_tide_gets_the_tank_of_the_same_water_at_mean_sea_level() {
        // The same sea two ways: a beach saved at a tide 1 m below mean sea level, and the same
        // beach 1 m higher saved at mean sea level. The water under the wave is the same, so the
        // slice must build the same tank: bed, surface and potential, node for node.
        let tank_for = |name: &str, raise: f64, tide: f64| {
            let dir =
                std::env::temp_dir().join(format!("wavesim-slice-{name}-{}", std::process::id()));
            let _ = std::fs::remove_dir_all(&dir);
            std::fs::create_dir_all(&dir).unwrap();
            let x: Vec<f64> = (0..=400).map(f64::from).collect();
            // Still water 5 m deep under the crest at x = 200, rising 1 in 40.
            let depth = |x: f64| 10.0 - x / 40.0;
            let z: Vec<f64> = x.iter().map(|&x| -depth(x) - 1.0 + raise).collect();
            let doc = serde_json::json!({ "name": "plane", "x": x, "z": z, "z_bed": z });
            let line = dir.join("line.json");
            std::fs::write(&line, doc.to_string()).unwrap();
            let eta: Vec<f64> = x
                .iter()
                .map(|&x| (std::f64::consts::TAU * (x - 200.0) / 107.0).cos())
                .collect();
            let ubar: Vec<f64> = x
                .iter()
                .zip(&eta)
                .map(|(&x, &e)| {
                    if depth(x) > 0.0 {
                        (G / depth(x)).sqrt() * e
                    } else {
                        0.0
                    }
                })
                .collect();
            let doc = serde_json::json!({
                "format": "wavesim-handoff", "depth": 5.0, "time": 300.0, "crest": 200.0,
                "x": x, "eta": eta, "ubar": ubar, "broke_seaward_at": null,
                "tide_m": tide, "wave_period_s": 16.0, "wave_height_m": 2.5,
            });
            let saved = dir.join("handoff.json");
            std::fs::write(&saved, doc.to_string()).unwrap();
            let opts = SliceOptions {
                case: Case::Steep,
                depth: 10.0,
                height: 2.5,
                finest: 0.6,
                frame_every: 4,
                out: dir.join("slice"),
                max_wall_seconds: Some(0.0),
                handoff_depth: None,
                line: Some(line.clone()),
                period: None,
                handoff_file: Some(saved.clone()),
            };
            let h = line_tank(&opts, &line, Source::Run(saved)).unwrap();
            let _ = std::fs::remove_dir_all(&dir);
            h
        };
        let low = tank_for("low-tide", 0.0, -1.0);
        let raised = tank_for("raised", 1.0, 0.0);
        let close = |a: &[(f64, f64)], b: &[(f64, f64)]| {
            a.len() == b.len()
                && a.iter()
                    .zip(b)
                    .all(|(p, q)| (p.0 - q.0).abs() < 1e-9 && (p.1 - q.1).abs() < 1e-9)
        };
        assert!(close(&low.profile, &raised.profile), "profiles differ");
        assert!(close(&low.tank.bed, &raised.tank.bed), "beds differ");
        assert!(
            close(&low.tank.surface, &raised.tank.surface),
            "surfaces differ"
        );
        assert!(
            low.tank
                .phi
                .iter()
                .zip(&raised.tank.phi)
                .all(|(a, b)| (a - b).abs() < 1e-9),
            "potentials differ"
        );
        // Under the crest the line is 6 m below mean sea level; at the run's tide, 1 m below it,
        // the slice sees the 5 m of water the run had, not 6.
        let d = depth_at(&low.profile, 200.0);
        assert!((d - 5.0).abs() < 0.1, "{d} m under the crest");
        assert_eq!(low.record["tide"], serde_json::json!(-1.0));
        assert_eq!(low.record["swell_period"], serde_json::json!(16.0));
    }
}
