//! A small optimiser for a pool (`wavesim pool design`): Nelder–Mead over a few of a pool's numbers,
//! scored by what a run of each version gives a surfer. Pure, with no new dependency.
//!
//! A design file names the pool, which of its numbers may change and between what limits, and the
//! wave wanted: a peel speed, how far along the break it must hold, how high the wave must be where
//! it breaks, and how much a wave's energy counts against that. Every version is run as `wavesim
//! pool` runs it, and the best so far is kept as a pool file of its own.

use std::path::{Path, PathBuf};
use std::time::Instant;

use serde::{Deserialize, Serialize};

use super::metrics::{BreakPoint, Report};
use super::run::{PoolOptions, estimate_pool};
use super::spec::PoolSpec;
use crate::{Error, human, setup};

pub const DESIGN_FORMAT: &str = "wavesim-pool-design";

/// A score above every one a run can get: a version the pool's own checks refuse. One outside the
/// limits scores more again, the further out the more.
const REFUSED: f64 = 4.0;
const OUTSIDE: f64 = 5.0;

/// The first simplex reaches this share of each number's range from the start.
const FIRST_STEP: f64 = 0.15;

/// The optimiser stops once every corner of the simplex is within this share of each range of the
/// best, and their scores within [`SCORE_TOLERANCE`] of each other.
const RANGE_TOLERANCE: f64 = 0.005;
const SCORE_TOLERANCE: f64 = 1e-4;

/// The numbers of a pool a design can change.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Knob {
    /// The reef's angle to the row of modules, degrees.
    ReefAngleDeg,
    /// How far down the pool the reef's point is, m.
    ReefXM,
    /// The last ramp's slope: how far it runs for each metre it rises.
    RampRun,
    /// The depth the last ramp rises to, the shelf's, m.
    ShelfM,
    /// The wave's height where it is made, m. The modules' stroke follows from it.
    WaveHeightM,
    /// How long after its neighbour each module pushes, s.
    ModuleDelayS,
    /// How much harder the strongest module pushes than the weakest, as a share.
    ModuleTaper,
}

impl Knob {
    fn get(self, spec: &PoolSpec) -> f64 {
        let last = spec
            .reef
            .ramps
            .last()
            .copied()
            .unwrap_or((0.0, spec.depth_m));
        match self {
            Self::ReefAngleDeg => spec.reef.angle_deg,
            Self::ReefXM => spec.reef.point_m.0,
            Self::RampRun => last.0,
            Self::ShelfM => last.1,
            Self::WaveHeightM => spec.wave.height_m,
            Self::ModuleDelayS => spec.modules.delay_s,
            Self::ModuleTaper => spec.modules.taper,
        }
    }

    fn set(self, spec: &mut PoolSpec, v: f64) {
        let last = spec.reef.ramps.last_mut();
        match (self, last) {
            (Self::ReefAngleDeg, _) => spec.reef.angle_deg = v,
            (Self::ReefXM, _) => spec.reef.point_m.0 = v,
            (Self::RampRun, Some(r)) => r.0 = v,
            (Self::ShelfM, Some(r)) => r.1 = v,
            (Self::WaveHeightM, _) => spec.wave.height_m = v,
            (Self::ModuleDelayS, _) => spec.modules.delay_s = v,
            (Self::ModuleTaper, _) => spec.modules.taper = v,
            (Self::RampRun | Self::ShelfM, None) => {}
        }
    }
}

/// One number the design may change, and its limits.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Vary {
    pub what: Knob,
    pub from: f64,
    pub to: f64,
    /// Where to start; by default the pool's own value, or for the reef's angle the one a straight
    /// reef would need for the peel speed wanted ([`start_angle`]).
    #[serde(default)]
    pub start: Option<f64>,
}

/// The wave wanted.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Aim {
    /// The slowest and the fastest peel wanted, m/s.
    pub peel_speed_ms: (f64, f64),
    /// How far along the break the peel must hold, unbroken, m. On a mirrored pool, each way.
    #[serde(default)]
    pub length_m: f64,
    /// The lowest crest wanted where it breaks, m.
    #[serde(default)]
    pub height_m: f64,
    /// How much the wave's energy counts, as a share of the first version's: the aims above each
    /// count up to 1 when they are missed entirely.
    #[serde(default = "energy_weight")]
    pub energy_weight: f64,
}

fn energy_weight() -> f64 {
    0.1
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Design {
    pub format: String,
    pub version: u32,
    pub name: String,
    #[serde(default)]
    pub description: String,
    /// The pool's file, from the design file's folder.
    pub pool: PathBuf,
    pub vary: Vec<Vary>,
    pub aim: Aim,
    /// The most pool runs it may make.
    pub max_runs: usize,
    /// Frames this far apart in each run, s: only the scores are needed, so few.
    #[serde(default = "frame_interval")]
    pub frame_interval_s: f64,
}

fn frame_interval() -> f64 {
    5.0
}

impl Design {
    /// A design and the pool it starts from, both checked.
    pub fn read(path: &Path) -> Result<(Self, PoolSpec), Error> {
        let wrong = |why: String| setup(format!("{}: {why}", path.display()));
        let text = std::fs::read_to_string(path).map_err(|e| wrong(e.to_string()))?;
        let design: Self = serde_json::from_str(&text)
            .map_err(|e| wrong(format!("not a {DESIGN_FORMAT}: {e}")))?;
        if design.format != DESIGN_FORMAT || design.version != 1 {
            return Err(wrong(format!("not a {DESIGN_FORMAT} of version 1")));
        }
        let pool = path.parent().unwrap_or(Path::new(".")).join(&design.pool);
        let spec = PoolSpec::read(&pool)?;
        design.check(&spec).map_err(|e| wrong(e.to_string()))?;
        Ok((design, spec))
    }

    pub fn check(&self, spec: &PoolSpec) -> Result<(), Error> {
        if self.vary.is_empty() || self.vary.len() > 7 {
            return Err(setup(format!(
                "a design varies 1 to 7 of the pool's numbers, not {}",
                self.vary.len()
            )));
        }
        for (n, v) in self.vary.iter().enumerate() {
            if self.vary[..n].iter().any(|w| w.what == v.what) {
                return Err(setup(format!("{:?} is varied twice", v.what)));
            }
            if !(v.from.is_finite() && v.to.is_finite() && v.from < v.to) {
                return Err(setup(format!(
                    "{:?} from {} to {}: the limits must be two numbers, the lower first",
                    v.what, v.from, v.to
                )));
            }
            if let Some(s) = v.start
                && !(v.from..=v.to).contains(&s)
            {
                return Err(setup(format!(
                    "{:?} starts at {s}, outside its limits {} to {}",
                    v.what, v.from, v.to
                )));
            }
            if matches!(v.what, Knob::RampRun | Knob::ShelfM) && spec.reef.ramps.is_empty() {
                return Err(setup(format!("{:?}: the pool's reef has no ramp", v.what)));
            }
        }
        let (lo, hi) = self.aim.peel_speed_ms;
        let aims = [self.aim.length_m, self.aim.height_m, self.aim.energy_weight];
        if !(lo > 0.0 && hi >= lo && hi.is_finite() && aims.iter().all(|a| *a >= 0.0)) {
            return Err(setup(
                "the aim: a peel speed from a positive number up, and a length, a height and an \
                 energy weight of zero or more",
            ));
        }
        if self.max_runs == 0 || self.frame_interval_s.is_nan() || self.frame_interval_s <= 0.0 {
            return Err(setup(
                "a design needs at least one run, and frames apart in time",
            ));
        }
        Ok(())
    }

    /// The pool at a point of the design: one number for each it varies, in order.
    pub fn pool_at(&self, spec: &PoolSpec, values: &[f64]) -> PoolSpec {
        let mut s = spec.clone();
        for (v, &x) in self.vary.iter().zip(values) {
            v.what.set(&mut s, x);
        }
        s
    }

    /// Where it starts.
    pub fn start(&self, spec: &PoolSpec) -> Vec<f64> {
        let clamp = |v: &Vary, x: f64| x.clamp(v.from, v.to);
        let mut values: Vec<f64> = self
            .vary
            .iter()
            .map(|v| clamp(v, v.start.unwrap_or_else(|| v.what.get(spec))))
            .collect();
        // The reef's angle, or failing that the modules' delay, from the formula.
        let (lo, hi) = self.aim.peel_speed_ms;
        let speed = 0.5 * (lo + hi);
        let unset = |k: Knob| {
            self.vary
                .iter()
                .position(|v| v.what == k && v.start.is_none())
        };
        let varied = |k: Knob| self.vary.iter().any(|v| v.what == k);
        if let Some(n) = unset(Knob::ReefAngleDeg) {
            if let Some(angle) = start_angle(&self.pool_at(spec, &values), speed) {
                values[n] = clamp(&self.vary[n], angle);
            }
        } else if let Some(n) = unset(Knob::ModuleDelayS)
            && !varied(Knob::ReefAngleDeg)
            && let Some(delay) = start_delay(&self.pool_at(spec, &values), speed)
        {
            values[n] = clamp(&self.vary[n], delay);
        }
        values
    }
}

/// The reef's angle, degrees, at which a long straight reef peels at `speed`: every place along it
/// sees the same wave a little later, so the break runs along it at `c / sin θ`, with `c` the wave's
/// speed and `θ` the angle between the wave and the reef. `None` if the wave is faster than that.
pub fn start_angle(spec: &PoolSpec, speed: f64) -> Option<f64> {
    let sine = spec.speed() / speed;
    let wave = spec.wave_angle().unwrap_or(0.0);
    (sine < 1.0).then(|| (sine.asin() - wave).to_degrees())
}

/// The modules' delay, s, that turns the wave so that the reef as it is peels at `speed` by the same
/// formula as [`start_angle`]. `None` if no angle does.
pub fn start_delay(spec: &PoolSpec, speed: f64) -> Option<f64> {
    let sine = spec.speed() / speed;
    (sine < 1.0).then(|| {
        let wave = sine.asin() - spec.reef.angle_deg.to_radians();
        let module = spec.width_m / spec.modules.count as f64;
        module * wave.sin() / spec.speed()
    })
}

/// What a run scored against the aim; lower is better, 0 meets every aim at no energy.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct Score {
    pub total: f64,
    /// How far the peel misses the speeds wanted, as a share of the middle of them, averaged along
    /// the break. A row that breaks all at once misses by 1, as far as any.
    pub peel: f64,
    /// How far the crest is below the height wanted, as a share of it, averaged along the break.
    pub height: f64,
    /// How far short of the length wanted the longest stretch that meets both falls, as a share.
    pub length: f64,
    /// The energy's share, weighted.
    pub energy: f64,
    /// That longest stretch, m.
    pub stretch_m: f64,
    pub median_peel_ms: Option<f64>,
    pub mean_height_m: Option<f64>,
    pub energy_kwh: Option<f64>,
}

/// Score a run's report. `energy_ref` is the energy its share is taken of, J.
///
/// Each miss counts in proportion, not squared: a squared miss is so small near the aim that a
/// little less energy would buy a wave a little short of it. In proportion, a miss costs more than
/// the energy it saves, and the best design meets the aim exactly.
pub fn score(report: &Report, aim: &Aim, energy_ref: f64) -> Score {
    let (lo, hi) = aim.peel_speed_ms;
    let mid = 0.5 * (lo + hi);
    let points: Vec<&BreakPoint> = report.metrics.break_line.iter().flatten().collect();
    let peel_miss = |p: &BreakPoint| match p.peel_speed_ms.map(f64::abs) {
        Some(v) => ((lo - v).max(v - hi).max(0.0) / mid).min(1.0),
        None => 1.0,
    };
    let height_miss = |p: &BreakPoint| match (aim.height_m > 0.0, p.height_m) {
        (false, _) => 0.0,
        (true, Some(h)) => ((aim.height_m - h).max(0.0) / aim.height_m).min(1.0),
        (true, None) => 1.0,
    };
    let mean = |f: &dyn Fn(&BreakPoint) -> f64| match points.len() {
        0 => 1.0,
        n => points.iter().map(|p| f(p)).sum::<f64>() / n as f64,
    };
    let peel = mean(&peel_miss);
    let height = mean(&height_miss);

    // The longest stretch of neighbouring rows where both are met.
    let mut stretch_m: f64 = 0.0;
    let mut from: Option<&BreakPoint> = None;
    let mut last: Option<&BreakPoint> = None;
    for p in report.metrics.break_line.iter() {
        let good = p
            .as_ref()
            .filter(|p| peel_miss(p) == 0.0 && height_miss(p) == 0.0);
        match (good, last) {
            // Arc length runs on within a stretch of the break line, and starts again after a gap.
            (Some(p), Some(l)) if p.along_m > l.along_m => last = Some(p),
            (Some(p), _) => (from, last) = (Some(p), Some(p)),
            (None, _) => (from, last) = (None, None),
        }
        if let (Some(f), Some(l)) = (from, last) {
            stretch_m = stretch_m.max(l.along_m - f.along_m);
        }
    }
    let length = if aim.length_m > 0.0 {
        (1.0 - stretch_m / aim.length_m).max(0.0)
    } else {
        0.0
    };
    let energy = match report.energy_j {
        Some(e) if energy_ref > 0.0 => aim.energy_weight * e / energy_ref,
        _ => 0.0,
    };

    let mut speeds: Vec<f64> = points
        .iter()
        .filter_map(|p| p.peel_speed_ms.map(f64::abs))
        .collect();
    speeds.sort_by(f64::total_cmp);
    let heights: Vec<f64> = points.iter().filter_map(|p| p.height_m).collect();
    Score {
        total: peel + height + length + energy,
        peel,
        height,
        length,
        energy,
        stretch_m,
        median_peel_ms: (!speeds.is_empty()).then(|| speeds[speeds.len() / 2]),
        mean_height_m: (!heights.is_empty())
            .then(|| heights.iter().sum::<f64>() / heights.len() as f64),
        energy_kwh: report.energy_j.map(|e| e / 3.6e6),
    }
}

/// Where Nelder–Mead ended.
#[derive(Clone, Debug, PartialEq)]
pub struct Minimum {
    pub x: Vec<f64>,
    pub f: f64,
    pub evaluations: usize,
    /// The simplex shrank to the tolerances; otherwise `f` said stop, or the evaluations ran out.
    pub converged: bool,
}

/// Nelder and Mead's (1965) simplex method, with the usual coefficients: reflect 1, expand 2,
/// contract and shrink by a half. `f` returns `None` to stop; the best point so far is returned.
/// It stops once every corner is within `x_tol` of the best in every coordinate and their values
/// within `f_tol`, or after `max_evals` evaluations.
pub fn nelder_mead(
    mut f: impl FnMut(&[f64]) -> Option<f64>,
    start: &[f64],
    step: &[f64],
    x_tol: f64,
    f_tol: f64,
    max_evals: usize,
) -> Minimum {
    let n = start.len();
    let mut evals = 0;
    let mut stopped = false;
    let mut eval = |x: &[f64], evals: &mut usize, stopped: &mut bool| -> f64 {
        if *stopped || *evals >= max_evals {
            *stopped = true;
            return f64::INFINITY;
        }
        *evals += 1;
        match f(x) {
            Some(v) => v,
            None => {
                *stopped = true;
                f64::INFINITY
            }
        }
    };
    let mut simplex: Vec<(Vec<f64>, f64)> = Vec::with_capacity(n + 1);
    let v = eval(start, &mut evals, &mut stopped);
    simplex.push((start.to_vec(), v));
    for k in 0..n {
        let mut x = start.to_vec();
        x[k] += step[k];
        let v = eval(&x, &mut evals, &mut stopped);
        simplex.push((x, v));
    }
    let mut converged = false;
    while !stopped {
        simplex.sort_by(|a, b| a.1.total_cmp(&b.1));
        let best = &simplex[0];
        let spread_x = simplex[1..]
            .iter()
            .flat_map(|(x, _)| x.iter().zip(&best.0).map(|(a, b)| (a - b).abs()))
            .fold(0.0, f64::max);
        if spread_x <= x_tol && simplex[n].1 - best.1 <= f_tol {
            converged = true;
            break;
        }
        let centroid: Vec<f64> = (0..n)
            .map(|k| simplex[..n].iter().map(|(x, _)| x[k]).sum::<f64>() / n as f64)
            .collect();
        let along = |t: f64| -> Vec<f64> {
            centroid
                .iter()
                .zip(&simplex[n].0)
                .map(|(c, w)| c + t * (c - w))
                .collect()
        };
        let reflected = along(1.0);
        let fr = eval(&reflected, &mut evals, &mut stopped);
        if fr < simplex[0].1 {
            let expanded = along(2.0);
            let fe = eval(&expanded, &mut evals, &mut stopped);
            simplex[n] = if fe < fr {
                (expanded, fe)
            } else {
                (reflected, fr)
            };
        } else if fr < simplex[n - 1].1 {
            simplex[n] = (reflected, fr);
        } else {
            // Contract towards the better of the worst point and its reflection.
            let (t, worst) = if fr < simplex[n].1 {
                (0.5, fr)
            } else {
                (-0.5, simplex[n].1)
            };
            let contracted = along(t);
            let fc = eval(&contracted, &mut evals, &mut stopped);
            if fc < worst {
                simplex[n] = (contracted, fc);
            } else {
                let best = simplex[0].0.clone();
                for corner in simplex.iter_mut().skip(1) {
                    let x: Vec<f64> = corner
                        .0
                        .iter()
                        .zip(&best)
                        .map(|(x, b)| b + 0.5 * (x - b))
                        .collect();
                    let v = eval(&x, &mut evals, &mut stopped);
                    *corner = (x, v);
                }
            }
        }
    }
    simplex.sort_by(|a, b| a.1.total_cmp(&b.1));
    let (x, f) = simplex.swap_remove(0);
    Minimum {
        x,
        f,
        evaluations: evals,
        converged,
    }
}

/// One version of the pool the design tried.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Tried {
    pub n: usize,
    /// One for each number the design varies, in its order.
    pub values: Vec<f64>,
    /// `"ran"`; `"as try n"` where it is a version tried before, which is not run again; or why it
    /// did not run.
    pub outcome: String,
    pub score: Option<Score>,
    pub total: f64,
    pub wall_seconds: f64,
    pub run: Option<PathBuf>,
}

/// What a design found.
#[derive(Clone, Debug, PartialEq)]
pub struct Designed {
    pub tried: Vec<Tried>,
    /// Of `tried`.
    pub best: Option<usize>,
    pub best_pool: Option<PathBuf>,
    pub runs: usize,
    pub converged: bool,
    /// Why it stopped, if not converged.
    pub stopped: Option<String>,
    pub wall_seconds: f64,
}

/// Run a design: `run` runs one pool into a folder with a time limit and returns its report, as
/// [`super::run_pool`] does; `on_tried` hears of every version tried. It writes `design.json`, every
/// version tried and how it scored, after each run, and the best so far as `best.json`, a pool
/// file, both in `opts.out`.
pub fn design(
    design: &Design,
    pool: &PoolSpec,
    opts: &PoolOptions,
    mut run: impl FnMut(&PoolSpec, &PoolOptions) -> Result<Report, Error>,
    mut on_tried: impl FnMut(&Tried),
) -> Result<Designed, Error> {
    let started = Instant::now();
    let start = design.start(pool);
    let first = design.pool_at(pool, &start);
    first
        .check()
        .map_err(|e| setup(format!("the design's starting pool: {e}")))?;
    let per_run = |spec: &PoolSpec| {
        let mut s = spec.clone();
        s.frame_interval_s = design.frame_interval_s;
        s
    };
    let estimate = estimate_pool(&per_run(&first), opts);
    if let Some(limit) = opts.max_wall_seconds
        && estimate * design.max_runs as f64 > limit
    {
        return Err(setup(format!(
            "{} runs of about {} each could take {}, more than its limit of {}; allow it with a \
             larger --max-minutes, run it on GitHub, or try fewer runs",
            design.max_runs,
            human(estimate),
            human(estimate * design.max_runs as f64),
            human(limit)
        )));
    }
    std::fs::create_dir_all(&opts.out)
        .map_err(|e| setup(format!("{}: {e}", opts.out.display())))?;

    // The search runs over each number's range taken as 0 to 1.
    let unit = |values: &[f64]| -> Vec<f64> {
        design
            .vary
            .iter()
            .zip(values)
            .map(|(v, x)| (x - v.from) / (v.to - v.from))
            .collect()
    };
    let real = |u: &[f64]| -> Vec<f64> {
        design
            .vary
            .iter()
            .zip(u)
            .map(|(v, x)| v.from + x * (v.to - v.from))
            .collect()
    };
    let u0 = unit(&start);
    let step: Vec<f64> = u0
        .iter()
        .map(|&u| {
            if u + FIRST_STEP <= 1.0 {
                FIRST_STEP
            } else {
                -FIRST_STEP
            }
        })
        .collect();

    let mut tried: Vec<Tried> = Vec::new();
    let mut best: Option<usize> = None;
    let mut runs = 0;
    let mut energy_ref = 0.0;
    let mut stopped: Option<String> = None;
    let mut failure: Option<Error> = None;
    let best_pool = opts.out.join("best.json");
    let objective = |u: &[f64]| -> Option<f64> {
        let values = real(u);
        let n = tried.len();
        let outside: f64 = u.iter().map(|&x| (-x).max(x - 1.0).max(0.0).powi(2)).sum();
        let mut t = Tried {
            n,
            values: values.clone(),
            outcome: String::new(),
            score: None,
            total: 0.0,
            wall_seconds: 0.0,
            run: None,
        };
        let spec = per_run(&design.pool_at(pool, &values));
        // The simplex comes back to a corner now and then: a run is the same run again.
        let again = tried
            .iter()
            .find(|t| t.values == values && t.score.is_some())
            .cloned();
        if let Some(before) = again {
            t.outcome = format!("as try {}", before.n);
            t.score = before.score;
            t.total = before.total;
            t.run = before.run;
        } else if outside > 0.0 {
            t.outcome = "outside the limits".into();
            t.total = OUTSIDE + outside;
        } else if let Err(e) = spec.check() {
            t.outcome = format!("refused: {e}");
            t.total = REFUSED;
        } else {
            if runs >= design.max_runs {
                stopped = Some(format!("made its {} runs", design.max_runs));
                return None;
            }
            let left = opts
                .max_wall_seconds
                .map(|limit| limit - started.elapsed().as_secs_f64());
            if left.is_some_and(|left| left < estimate_pool(&spec, opts)) {
                stopped = Some("out of time for another run".into());
                return None;
            }
            let dir = opts.out.join(format!("run-{n:02}"));
            let one = PoolOptions {
                out: dir.clone(),
                max_wall_seconds: left,
                ..opts.clone()
            };
            let clock = Instant::now();
            let report = match run(&spec, &one) {
                Ok(r) => r,
                Err(e) => {
                    failure = Some(e);
                    return None;
                }
            };
            runs += 1;
            if energy_ref == 0.0 {
                energy_ref = report.energy_j.unwrap_or(0.0);
            }
            let s = score(&report, &design.aim, energy_ref);
            t.outcome = "ran".into();
            t.total = s.total;
            t.score = Some(s);
            t.wall_seconds = clock.elapsed().as_secs_f64();
            t.run = Some(dir);
        }
        let total = t.total;
        let better = t.outcome == "ran" && best.is_none_or(|b| total < tried[b].total);
        on_tried(&t);
        tried.push(t);
        if better {
            best = Some(n);
            let mut keep = design.pool_at(pool, &values);
            keep.name = format!("{}-{}", pool.name, design.name);
            if let Err(e) = write_json(&best_pool, &keep) {
                failure = Some(e);
                return None;
            }
        }
        if let Err(e) = write_log(&opts.out, design, pool, &tried, best) {
            failure = Some(e);
            return None;
        }
        Some(total)
    };
    // Each version that is not run costs nothing, so the evaluations are bounded only loosely.
    let found = nelder_mead(
        objective,
        &u0,
        &step,
        RANGE_TOLERANCE,
        SCORE_TOLERANCE,
        20 * design.max_runs + 20,
    );
    if let Some(e) = failure {
        return Err(e);
    }
    Ok(Designed {
        tried,
        best,
        best_pool: best.map(|_| best_pool),
        runs,
        converged: found.converged,
        stopped: (!found.converged).then(|| stopped.unwrap_or_else(|| "too many tries".into())),
        wall_seconds: started.elapsed().as_secs_f64(),
    })
}

fn write_json(path: &Path, value: &impl Serialize) -> Result<(), Error> {
    let text = serde_json::to_string_pretty(value).map_err(|source| waveio::Error::Json {
        path: path.to_path_buf(),
        source,
    })?;
    std::fs::write(path, text + "\n").map_err(|e| setup(format!("{}: {e}", path.display())))
}

fn write_log(
    out: &Path,
    design: &Design,
    pool: &PoolSpec,
    tried: &[Tried],
    best: Option<usize>,
) -> Result<(), Error> {
    write_json(
        &out.join("design.json"),
        &serde_json::json!({
            "format": "wavesim-pool-design-log",
            "version": 1,
            "design": design,
            "pool": pool.name,
            "varies": design.vary.iter().map(|v| v.what).collect::<Vec<_>>(),
            "tried": tried,
            "best": best,
        }),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rosenbrock(x: &[f64]) -> f64 {
        (1.0 - x[0]).powi(2) + 100.0 * (x[1] - x[0] * x[0]).powi(2)
    }

    #[test]
    fn nelder_mead_finds_rosenbrock_s_minimum() {
        let m = nelder_mead(
            |x| Some(rosenbrock(x)),
            &[-1.2, 1.0],
            &[0.1, 0.1],
            1e-9,
            1e-16,
            500,
        );
        eprintln!("Rosenbrock: {} evaluations, at {:?}", m.evaluations, m.x);
        assert!(m.converged, "{m:?}");
        assert!(m.evaluations < 500, "{m:?}");
        for x in &m.x {
            assert!((x - 1.0).abs() < 1e-6, "{m:?}");
        }
    }

    #[test]
    fn nelder_mead_stops_when_asked_with_the_best_so_far() {
        let mut calls = 0;
        let m = nelder_mead(
            |x| {
                calls += 1;
                (calls <= 10).then(|| (x[0] - 3.0).powi(2))
            },
            &[0.0],
            &[1.0],
            1e-9,
            1e-12,
            500,
        );
        assert!(!m.converged);
        assert_eq!(m.evaluations, 11);
        assert!(m.f.is_finite() && m.f < 9.0, "{m:?}");
    }

    #[test]
    fn a_quadratic_s_minimum_is_found_in_three_dimensions() {
        let m = nelder_mead(
            |x| {
                Some(
                    (x[0] - 1.0).powi(2) + 2.0 * (x[1] + 0.5).powi(2) + 3.0 * (x[2] - 0.25).powi(2),
                )
            },
            &[0.0, 0.0, 0.0],
            &[0.2, 0.2, 0.2],
            1e-8,
            1e-14,
            1000,
        );
        assert!(m.converged);
        for (x, want) in m.x.iter().zip([1.0, -0.5, 0.25]) {
            assert!((x - want).abs() < 1e-6, "{m:?}");
        }
    }
}
