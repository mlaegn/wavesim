//! A pool as a file describes it (`wavesim-pool`): the basin, its reef, the row of wave-maker
//! modules at one end and the beach that absorbs the wave at the other. Checked as a design before
//! anything runs.
//!
//! `x` runs down the pool, from the modules at 0 to the beach, and `y` across it. The floor is flat,
//! then a reef, then a shelf as far as the beach. A wave is a solitary wave, one hump on still water.

use std::path::Path;

use serde::{Deserialize, Serialize};
use wavecore::{FluxHistory, FluxSource, G, KH_CUT, MAX_LOSS, SIGMA_DEPTHS, Sponge};
use waveio::Bed;

use super::PoolBed;
use super::metrics::Settings;
use crate::{Error, setup};

pub const POOL_FORMAT: &str = "wavesim-pool";

/// The tallest crest where it is made, over the total depth beneath it. From 0.30 on, the solver's
/// default switch takes a wave to be breaking.
pub const MAX_CREST_SHARE: f64 = 0.28;

/// The fewest cells a wave may be high. It breaks where its front is 30 degrees steep, and on wider
/// cells than this a front cannot get that steep, so the wave would seem never to break. The break
/// rule was tested down to this.
pub const MIN_CELLS_HIGH: f64 = 2.4;

/// A push is followed to this many of the solitary wave's own time scale either side of its peak,
/// where it is down to 2 parts in 10,000.
const PUSH_REACH: f64 = 5.0;

/// The share of a solitary wave's spectrum, against its longest waves, below which what a row of
/// modules does to it does not matter.
const SPECTRUM_SHARE: f64 = 0.05;

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PoolSpec {
    pub format: String,
    pub version: u32,
    pub name: String,
    #[serde(default)]
    pub description: String,
    /// Down the pool and across it, m.
    pub length_m: f64,
    pub width_m: f64,
    /// The solver's cells, m.
    pub cell_m: f64,
    /// Of the still water where the wave is made, m.
    pub depth_m: f64,
    /// The pool is this and its mirror image beyond `y = 0`: a symmetric pool needs only half a
    /// run, since a wall is a mirror. Every number a run gives is of this half.
    #[serde(default)]
    pub mirrored: bool,
    pub wave: Wave,
    pub modules: Modules,
    pub reef: Reef,
    /// `None` is a wall.
    #[serde(default)]
    pub beach: Option<Beach>,
    #[serde(default)]
    pub ride: Ride,
    /// A run stops when the pool is calm again, and no later than this, s.
    pub max_duration_s: f64,
    pub frame_interval_s: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Wave {
    /// The crest above still water where it is made, m.
    pub height_m: f64,
}

/// A row of equal modules along the whole of `x = 0`.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Modules {
    pub count: usize,
    /// How long after its neighbour each one pushes, going up in `y`, s: 0 sends the wave straight
    /// down the pool, more turns it towards `+y`.
    #[serde(default)]
    pub delay_s: f64,
    /// How much harder the strongest module pushes than the weakest, as a share: 0 makes every
    /// module the same. Positive makes them stronger going up in `y`, negative going down, in
    /// equal steps. The weakest makes the wave's height; the strongest pushes `1 + |taper|` times
    /// as much, the same push scaled, so its wave is a little narrower than a solitary wave that
    /// high and sheds a small tail.
    #[serde(default, skip_serializing_if = "is_zero")]
    pub taper: f64,
}

fn is_zero(v: &f64) -> bool {
    *v == 0.0
}

impl Modules {
    /// How much harder than the weakest module the `m`-th of the row pushes, from 0.
    pub fn strength(&self, m: usize) -> f64 {
        if self.count < 2 {
            return 1.0;
        }
        let up = m as f64 / (self.count - 1) as f64;
        let share = if self.taper >= 0.0 { up } else { 1.0 - up };
        1.0 + self.taper.abs() * share
    }

    /// Their mean strength against the weakest's.
    pub fn mean_strength(&self) -> f64 {
        1.0 + 0.5 * self.taper.abs() * (self.count >= 2) as u8 as f64
    }
}

/// A reef whose foot is a straight line, or two that meet in a point.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Reef {
    /// Where its foot is nearest the modules, or furthest if `angle_deg` is negative: `x` and `y`,
    /// m. From there it falls back both ways.
    pub point_m: (f64, f64),
    /// Between the foot and the row of modules, degrees. 0 is a reef straight across the pool.
    pub angle_deg: f64,
    /// Its slopes from the foot up, each as how far it runs for each metre it rises, measured
    /// straight up the slope, and the depth it rises to, m.
    pub ramps: Vec<(f64, f64)>,
    /// Where the foot steps out of its straight line, to gather the wave into a peak.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub bulges: Vec<Bulge>,
}

/// A stretch of the reef that stands out towards the modules, the whole slope with it, and falls
/// back smoothly into the straight reef on both sides. The wave slows over it first and bends round
/// it, and is taller behind its tip.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Bulge {
    /// Its tip, across the pool, m.
    pub at_m: f64,
    /// How far out it stands at its tip, up the pool, m.
    pub reach_m: f64,
    /// From end to end across the pool, m.
    pub width_m: f64,
}

impl Bulge {
    /// How far it moves the reef towards the modules at `y`, m: a cosine squared, so it starts and
    /// ends without a corner.
    fn out(&self, y: f64) -> f64 {
        let u = (y - self.at_m) / self.width_m;
        if u.abs() < 0.5 {
            self.reach_m * (std::f64::consts::PI * u).cos().powi(2)
        } else {
            0.0
        }
    }

    /// How fast that changes across the pool where it changes fastest, halfway down its sides.
    fn steepest_side(&self) -> f64 {
        std::f64::consts::PI * self.reach_m / self.width_m
    }
}

/// An absorbing beach along the far end: the solver's sponge stands in for it.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Beach {
    pub width_m: f64,
    /// How fast it stills the water at the far wall, 1/s.
    pub strength: f64,
}

/// What counts as a ride ([`Settings`]).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields, default)]
pub struct Ride {
    pub min_height_m: f64,
    pub max_speed_ms: f64,
    pub min_length_m: f64,
}

impl Default for Ride {
    fn default() -> Self {
        let s = Settings::new(1.0, 1.0);
        Self {
            min_height_m: s.min_height_m,
            max_speed_ms: s.max_speed_ms,
            min_length_m: s.min_ride_m,
        }
    }
}

impl PoolSpec {
    /// Read a pool from its file, checked ([`PoolSpec::check`]).
    pub fn read(path: &Path) -> Result<Self, Error> {
        let wrong = |why: String| setup(format!("{}: {why}", path.display()));
        let text = std::fs::read_to_string(path).map_err(|e| wrong(e.to_string()))?;
        let spec: Self =
            serde_json::from_str(&text).map_err(|e| wrong(format!("not a {POOL_FORMAT}: {e}")))?;
        if spec.format != POOL_FORMAT || spec.version != 1 {
            return Err(wrong(format!("not a {POOL_FORMAT} of version 1")));
        }
        spec.check().map_err(|e| wrong(e.to_string()))?;
        Ok(spec)
    }

    /// Whether this can be run and believed: the first thing wrong with it, if anything is.
    pub fn check(&self) -> Result<(), Error> {
        let positive = [
            ("length_m", self.length_m),
            ("width_m", self.width_m),
            ("cell_m", self.cell_m),
            ("depth_m", self.depth_m),
            ("wave.height_m", self.wave.height_m),
            ("max_duration_s", self.max_duration_s),
            ("frame_interval_s", self.frame_interval_s),
        ];
        for (name, v) in positive {
            if !(v.is_finite() && v > 0.0) {
                return Err(setup(format!("{name} must be a positive number, got {v}")));
            }
        }
        for (name, v) in [("length_m", self.length_m), ("width_m", self.width_m)] {
            let cells = v / self.cell_m;
            if (cells - cells.round()).abs() > 1e-6 || cells < 4.0 {
                return Err(setup(format!(
                    "{name} is {v} m, which is not a whole number of cells of {} m, or under four",
                    self.cell_m
                )));
            }
        }
        self.check_reef()?;
        self.check_maker()?;
        self.check_beach()
    }

    fn check_reef(&self) -> Result<(), Error> {
        let Reef {
            point_m: (x, y),
            angle_deg: angle,
            ref ramps,
            ref bulges,
        } = self.reef;
        PoolBed {
            ramps: ramps.clone(),
            shelf: None,
        }
        .check(self.depth_m)?;
        if !(x.is_finite() && (0.0..=self.width_m).contains(&y)) {
            return Err(setup(format!(
                "the reef's point is at ({x}, {y}) m, outside the pool's width"
            )));
        }
        if !(angle.is_finite() && angle.abs() <= 80.0) {
            return Err(setup(format!(
                "a reef turned {angle} degrees: it can be turned up to 80"
            )));
        }
        for b in bulges {
            let Bulge {
                at_m,
                reach_m,
                width_m,
            } = *b;
            if !(reach_m.is_finite() && reach_m > 0.0 && width_m.is_finite() && width_m > 0.0) {
                return Err(setup(format!(
                    "a bulge reaching {reach_m} m out over {width_m} m: both must be positive"
                )));
            }
            if !(0.0..=self.width_m).contains(&at_m) {
                return Err(setup(format!(
                    "a bulge at {at_m} m across, outside the pool's width"
                )));
            }
        }
        // A bulge's sides are steeper than the reef's own slope: no steeper than a ramp may be.
        let turned = angle.to_radians().tan().abs();
        let sides: f64 = bulges.iter().map(Bulge::steepest_side).sum();
        let steepen = (1.0 + (turned + sides).powi(2)).sqrt() / (1.0 + turned.powi(2)).sqrt();
        let steepest = ramps.iter().map(|r| r.0).fold(f64::INFINITY, f64::min) / steepen;
        if !bulges.is_empty() && steepest < 1.0 {
            return Err(setup(format!(
                "a bulge's side could be as steep as 1 in {steepest:.2}, and the steepest a reef can \
                 be is 1 in 1: make it wider or shorter"
            )));
        }
        // The wave-makers push water in over a few metres, and take the floor there to be flat.
        let need = 3.0 * SIGMA_DEPTHS * self.depth_m;
        let nearest = (0..=self.cells(self.width_m))
            .map(|j| j as f64 * self.cell_m)
            .chain(bulges.iter().map(|b| b.at_m))
            .map(|y| self.foot(y))
            .fold(x, f64::min);
        if nearest < need {
            return Err(setup(format!(
                "the reef's foot comes within {nearest:.1} m of the modules: they need {need:.1} m \
                 of flat floor in front of them"
            )));
        }
        Ok(())
    }

    fn check_maker(&self) -> Result<(), Error> {
        let (h, depth) = (self.tallest(), self.depth_m);
        let share = h / (h + depth);
        if share > MAX_CREST_SHARE {
            return Err(setup(format!(
                "a wave {h:.2} m high made in {depth} m of water: its crest is {share:.2} of the depth \
                 beneath it, and past {MAX_CREST_SHARE} it is close to breaking where it is made; \
                 make it lower or the water deeper"
            )));
        }
        if h / self.cell_m < MIN_CELLS_HIGH - 1e-9 {
            return Err(setup(format!(
                "a wave {h} m high on cells of {} m: they are too wide to see it break; use cells of \
                 {:.2} m or less",
                self.cell_m,
                h / MIN_CELLS_HIGH
            )));
        }
        let Modules {
            count,
            delay_s,
            taper,
        } = self.modules;
        if count == 0 || !delay_s.is_finite() || !taper.is_finite() {
            return Err(setup(
                "a pool needs modules, a delay between them and a finite taper",
            ));
        }
        let module = self.width_m / count as f64;
        let Some(angle) = self.wave_angle() else {
            return Err(setup(format!(
                "modules {module:.1} m wide fired {delay_s} s apart: the firing runs along the row \
                 slower than the wave, so it sends none off at an angle"
            )));
        };
        let widest = self.shortest_wave() / (1.0 + angle.abs().sin());
        // Fired together they are one long paddle, however wide.
        if delay_s != 0.0 && module > widest {
            return Err(setup(format!(
                "modules {module:.1} m wide: fired in turn they send a second wave off at another \
                 angle unless they are under {widest:.1} m; use more of them"
            )));
        }
        let loss = FluxSource::at_wall(0.0, self.push()).loss(depth, true);
        if loss > MAX_LOSS {
            return Err(setup(format!(
                "the push this wave needs is too abrupt for {depth} m of water: {:.0}% of it would \
                 be lost",
                100.0 * loss
            )));
        }
        Ok(())
    }

    fn check_beach(&self) -> Result<(), Error> {
        let Some(Beach { width_m, strength }) = self.beach else {
            return Ok(());
        };
        if !(width_m > 0.0 && width_m < self.length_m && strength.is_finite() && strength > 0.0) {
            return Err(setup(format!(
                "a beach {width_m} m wide of strength {strength}: both must be positive, and it \
                 must fit in the pool"
            )));
        }
        let start = self.length_m - width_m;
        let deepest = [0.0, self.width_m, self.reef.point_m.1]
            .into_iter()
            .map(|y| self.depth_at(start, y))
            .fold(0.0, f64::max);
        if deepest > self.shelf() + 1e-6 {
            return Err(setup(format!(
                "the beach starts {start} m down the pool, still over the reef's slope (in up to \
                 {deepest:.2} m of water): it would take the wave away while it breaks; make the pool \
                 longer or the beach narrower"
            )));
        }
        let wavelength = (G * deepest).sqrt() * std::f64::consts::TAU / self.rate();
        if width_m < wavelength {
            return Err(setup(format!(
                "the beach is {width_m} m wide and stands in {deepest:.2} m of water, where \
                 the wave is {wavelength:.1} m long: a narrower beach than that sends it back"
            )));
        }
        Ok(())
    }

    /// `x` of the reef's foot at `y`, m.
    pub fn foot(&self, y: f64) -> f64 {
        let (x, at) = self.reef.point_m;
        let out: f64 = self.reef.bulges.iter().map(|b| b.out(y)).sum();
        x + (y - at).abs() * self.reef.angle_deg.to_radians().tan() - out
    }

    /// Still-water depth at `(x, y)`, m.
    pub fn depth_at(&self, x: f64, y: f64) -> f64 {
        let mut up = (x - self.foot(y)) * self.reef.angle_deg.to_radians().cos();
        let mut depth = self.depth_m;
        for &(run, to) in &self.reef.ramps {
            if up <= 0.0 {
                break;
            }
            let length = run * (depth - to);
            if up < length {
                return depth - up / run;
            }
            (up, depth) = (up - length, to);
        }
        depth
    }

    /// The depth of the shelf behind the reef, m.
    pub fn shelf(&self) -> f64 {
        self.reef.ramps.last().map_or(self.depth_m, |r| r.1)
    }

    /// The floor as the solver takes it, still water at zero.
    pub fn bed(&self) -> Bed {
        let (nx, ny) = (self.cells(self.length_m), self.cells(self.width_m));
        let at = |n: usize| (n as f64 + 0.5) * self.cell_m;
        let mut header = Bed::header_for(&self.name, nx, ny, self.cell_m, self.cell_m);
        header.description.clone_from(&self.description);
        Bed {
            header,
            elevation: (0..ny)
                .flat_map(|j| (0..nx).map(move |i| (i, j)))
                .map(|(i, j)| -self.depth_at(at(i), at(j)) as f32)
                .collect(),
        }
    }

    pub(super) fn cells(&self, length: f64) -> usize {
        (length / self.cell_m).round() as usize
    }

    /// The solitary wave's speed where it is made, m/s.
    pub fn speed(&self) -> f64 {
        (G * (self.depth_m + self.wave.height_m)).sqrt()
    }

    /// How fast the solitary wave passes, 1/s: its surface is `height / cosh(rate t)^2`.
    fn rate(&self) -> f64 {
        let (h, d) = (self.wave.height_m, self.depth_m);
        (3.0 * h / (4.0 * d * d * (d + h))).sqrt() * self.speed()
    }

    /// The angle the wave leaves the modules at, radians, positive towards `+y`. `None` if they
    /// are fired in turn slower than the wave runs along the row.
    pub fn wave_angle(&self) -> Option<f64> {
        let module = self.width_m / self.modules.count as f64;
        let sine = self.speed() * self.modules.delay_s / module;
        (sine.abs() < 1.0).then(|| sine.asin())
    }

    /// The tallest wave a module makes, m: the wave's height, or more under a taper.
    pub fn tallest(&self) -> f64 {
        let n = self.modules.count.max(1);
        self.wave.height_m * self.modules.strength(0).max(self.modules.strength(n - 1))
    }

    /// The shortest wave that matters in what the modules send, m: the tallest's.
    fn shortest_wave(&self) -> f64 {
        let (h, d) = (self.tallest(), self.depth_m);
        // A solitary wave's spectrum is `s / sinh s`, with `s = pi k / 2 kappa`.
        let mut s: f64 = 1.0;
        while s / s.sinh() > SPECTRUM_SHARE {
            s += 0.01;
        }
        let kappa = (3.0 * h / (4.0 * d * d * (d + h))).sqrt();
        let k = (2.0 * kappa * s / std::f64::consts::PI).min(KH_CUT / d);
        std::f64::consts::TAU / k
    }

    /// When the first module's push is at its strongest, s.
    pub(super) fn peak(&self) -> f64 {
        PUSH_REACH / self.rate()
    }

    /// When the last module has stopped, s.
    pub(super) fn last_push(&self) -> f64 {
        2.0 * self.peak() + self.modules.delay_s.abs() * (self.modules.count - 1) as f64
    }

    /// What the first module pushes in, per metre of its width.
    fn push(&self) -> FluxHistory {
        let (c, rate, peak) = (self.speed(), self.rate(), self.peak());
        let height = self.wave.height_m * self.wave_angle().unwrap_or(0.0).cos();
        FluxHistory::from_fn(0.02, 2.0 * peak, |t| {
            c * height / (rate * (t - peak)).cosh().powi(2)
        })
    }

    /// The row of modules.
    pub(super) fn sources(&self) -> Vec<FluxSource> {
        let Modules { count, delay_s, .. } = self.modules;
        let one = FluxSource::at_wall(0.0, self.push());
        if self.one_paddle() {
            return vec![one];
        }
        let mut row = one.row(0.0, self.width_m, count, delay_s);
        for (m, module) in row.iter_mut().enumerate() {
            module.history = module.history.clone().scaled(self.modules.strength(m));
        }
        row
    }

    /// Whether the modules push as one long paddle: all at once and all alike.
    pub(super) fn one_paddle(&self) -> bool {
        self.modules.delay_s == 0.0 && self.modules.taper == 0.0
    }

    /// The water all of them push in, m^3. The first fraction of a per cent of it belongs before the
    /// run starts (see [`FluxSource`]'s correction for the depth) and never enters the pool.
    pub fn pushed_volume(&self) -> f64 {
        self.push().volume() * self.width_m * self.modules.mean_strength()
    }

    /// How far a piston as deep as the water would have to move to push that in, m: the mean of
    /// the modules' under a taper.
    pub fn stroke(&self) -> f64 {
        self.push().volume() / self.depth_m * self.modules.mean_strength()
    }

    pub(super) fn sponge(&self) -> Option<Sponge> {
        self.beach.map(|b| {
            Sponge::new(self.cells(b.width_m), b.strength).edges(false, true, false, false)
        })
    }

    /// How fast the wave should break along the reef on the `+y` side of its point, m/s, if the
    /// reef were long and straight: every place then sees the same wave a little later. `None`
    /// where it would break all along it at once.
    pub fn expected_peel(&self) -> Option<f64> {
        let angle = self.reef.angle_deg.to_radians() + self.wave_angle()?;
        (angle.sin().abs() > 1e-6).then(|| (self.speed() / angle.sin()).abs())
    }

    /// What a run of this pool is judged by.
    pub fn settings(&self) -> Settings {
        Settings {
            from_x_m: 3.0 * SIGMA_DEPTHS * self.depth_m,
            min_height_m: self.ride.min_height_m,
            max_speed_ms: self.ride.max_speed_ms,
            min_ride_m: self.ride.min_length_m,
            ..Settings::new(self.depth_m, self.wave.height_m)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Half a pool 60 m wide with a reef falling back at 45 degrees.
    fn pool() -> PoolSpec {
        PoolSpec {
            format: POOL_FORMAT.into(),
            version: 1,
            name: "test".into(),
            description: String::new(),
            length_m: 140.0,
            width_m: 60.0,
            cell_m: 0.5,
            depth_m: 4.0,
            mirrored: true,
            wave: Wave { height_m: 1.2 },
            modules: Modules {
                count: 12,
                delay_s: 0.0,
                taper: 0.0,
            },
            reef: Reef {
                point_m: (25.0, 0.0),
                angle_deg: 45.0,
                ramps: vec![(6.0, 1.0), (4.0, 0.5)],
                bulges: Vec::new(),
            },
            beach: Some(Beach {
                width_m: 20.0,
                strength: 1.5,
            }),
            ride: Ride::default(),
            max_duration_s: 100.0,
            frame_interval_s: 0.5,
        }
    }

    #[test]
    fn the_floor_falls_back_from_the_reefs_point_at_its_angle_and_slope() {
        let p = pool();
        assert_eq!(p.depth_at(10.0, 5.0), 4.0);
        assert!((p.foot(20.0) - 45.0).abs() < 1e-9);
        // 10 m straight up the slope from the foot at y = 20 m: 1 in 6, the first ramp.
        let s = 0.5f64.sqrt();
        let up = |d: f64| p.depth_at(45.0 + d * s, 20.0 - d * s);
        assert!((up(6.0) - 3.0).abs() < 1e-9, "{}", up(6.0));
        // The second ramp starts 18 m up, in 1 m of water, and ends 2 m further on.
        assert!((up(18.0) - 1.0).abs() < 1e-9 && (up(19.0) - 0.75).abs() < 1e-9);
        assert_eq!(up(25.0), 0.5);
        // From a point in the middle it falls back both ways.
        let mut whole = p;
        whole.reef.point_m.1 = 30.0;
        assert_eq!(whole.depth_at(60.0, 10.0), whole.depth_at(60.0, 50.0));
        assert!(whole.depth_at(40.0, 30.0) < whole.depth_at(40.0, 20.0));
        let bed = whole.bed();
        assert_eq!((bed.header.nx, bed.header.ny), (280, 120));
        assert_eq!(bed.elevation[0], -4.0);
    }

    #[test]
    fn a_bulge_moves_the_whole_slope_out_and_nothing_beside_it() {
        let straight = pool();
        let mut p = pool();
        p.reef.bulges = vec![Bulge {
            at_m: 30.0,
            reach_m: 8.0,
            width_m: 20.0,
        }];
        assert!(p.check().is_ok());
        // At its tip every depth line stands 8 m further out, halfway down its sides 4 m.
        assert!((straight.foot(30.0) - p.foot(30.0) - 8.0).abs() < 1e-9);
        for y in [25.0, 35.0] {
            assert!((straight.foot(y) - p.foot(y) - 4.0).abs() < 1e-9);
        }
        for x in [50.0, 60.0, 75.0] {
            assert!((p.depth_at(x, 30.0) - straight.depth_at(x + 8.0, 30.0)).abs() < 1e-9);
        }
        // Beyond its ends the reef is as it was.
        for (x, y) in [(50.0, 19.9), (70.0, 40.1), (60.0, 0.0)] {
            assert_eq!(p.depth_at(x, y), straight.depth_at(x, y));
        }
        assert_eq!(p.shelf(), straight.shelf());
    }

    #[test]
    fn a_bulges_sides_are_no_steeper_than_the_check_takes_them_to_be() {
        let mut p = pool();
        let bulge = Bulge {
            at_m: 30.0,
            reach_m: 8.0,
            width_m: 20.0,
        };
        p.reef.bulges = vec![bulge];
        // The first ramp's steepest slope, measured on the floor itself.
        let e = 1e-4;
        let steepest = (0..4000)
            .map(|k| 18.0 + k as f64 * 0.006)
            .map(|y| {
                let x = p.foot(y) + 4.0;
                let along = (p.depth_at(x + e, y) - p.depth_at(x - e, y)) / (2.0 * e);
                let across = (p.depth_at(x, y + e) - p.depth_at(x, y - e)) / (2.0 * e);
                along.hypot(across)
            })
            .fold(0.0, f64::max);
        let turned = 45f64.to_radians().tan() + bulge.steepest_side();
        let expected = 45f64.to_radians().cos() * (1.0 + turned.powi(2)).sqrt() / 6.0;
        assert!(
            (steepest / expected - 1.0).abs() < 1e-3,
            "{steepest} against {expected}"
        );
    }

    #[test]
    fn a_reef_and_a_firing_order_turn_the_peel_the_same_way() {
        let mut p = pool();
        let c = p.speed();
        assert!((p.expected_peel().unwrap() - c / 45f64.to_radians().sin()).abs() < 1e-9);
        // A straight reef with the wave sent off at 30 degrees, and the two together.
        p.modules.delay_s = 5.0 * 0.5 / c;
        assert!((p.wave_angle().unwrap().to_degrees() - 30.0).abs() < 1e-9);
        assert!((p.expected_peel().unwrap() - c / 75f64.to_radians().sin()).abs() < 1e-9);
        p.reef.angle_deg = 0.0;
        assert!((p.expected_peel().unwrap() - 2.0 * c).abs() < 1e-9);
        p.modules.delay_s = 0.0;
        assert_eq!(p.expected_peel(), None);
    }

    #[test]
    fn a_solitary_wave_pushes_in_the_water_it_holds() {
        // Its volume per metre of crest is 2 H / kappa.
        let p = pool();
        let kappa = p.rate() / p.speed();
        let holds = 2.0 * 1.2 / kappa;
        assert!((p.pushed_volume() / 60.0 / holds - 1.0).abs() < 1e-3);
        assert!((p.stroke() - holds / 4.0).abs() < 1e-2);
    }

    #[test]
    fn a_taper_makes_each_module_push_a_step_harder_than_the_one_before() {
        let mut p = pool();
        let volume = p.pushed_volume();
        assert_eq!(p.sources().len(), 1);
        p.modules.taper = 0.22;
        let pushed: Vec<f64> = p.sources().iter().map(|m| m.history.volume()).collect();
        assert_eq!(pushed.len(), 12);
        for (m, v) in pushed.iter().enumerate() {
            assert!(
                (v / pushed[0] - (1.0 + 0.02 * m as f64)).abs() < 1e-12,
                "{m}: {v}"
            );
        }
        // The weakest makes the wave's height, and the rest push in more water.
        assert!((p.tallest() - 1.2 * 1.22).abs() < 1e-12);
        assert!((p.pushed_volume() / volume - 1.11).abs() < 1e-12);
        // Negative: strongest first, and the same water.
        p.modules.taper = -0.22;
        let back: Vec<f64> = p.sources().iter().map(|m| m.history.volume()).collect();
        assert!(
            back.iter()
                .rev()
                .zip(&pushed)
                .all(|(a, b)| (a - b).abs() < 1e-12)
        );
        assert!((p.pushed_volume() / volume - 1.11).abs() < 1e-12);
        // Fired in turn as well, each keeps its strength against the others (a turned wave is a
        // little lower, so all push a little less).
        p.modules.delay_s = 0.1;
        let both: Vec<f64> = p.sources().iter().map(|m| m.history.volume()).collect();
        let share = |v: &[f64]| v.iter().map(|x| x / v[11]).collect::<Vec<_>>();
        let (a, b) = (share(&both), share(&back));
        assert!(
            a.iter().zip(&b).all(|(a, b)| (a - b).abs() < 1e-12),
            "{a:?} {b:?}"
        );
        assert!(p.sources()[11].history.start > p.sources()[0].history.start);
    }

    #[test]
    fn a_pool_that_breaks_a_rule_is_refused_with_the_reason() {
        assert!(pool().check().is_ok());
        let refused = |change: &dyn Fn(&mut PoolSpec), why: &str| {
            let mut p = pool();
            change(&mut p);
            let e = p.check().unwrap_err().to_string();
            assert!(e.contains(why), "expected \"{why}\" in: {e}");
        };
        refused(
            &|p| p.wave.height_m = 1.7,
            "close to breaking where it is made",
        );
        refused(&|p| p.cell_m = 1.0, "too wide to see it break");
        refused(&|p| p.depth_m = -4.0, "depth_m must be a positive");
        refused(&|p| p.width_m = 60.2, "whole number of cells");
        refused(&|p| p.reef.ramps[0].1 = 0.4, "shallower");
        refused(&|p| p.reef.ramps.clear(), "at least one");
        refused(&|p| p.reef.point_m.0 = 5.0, "flat floor in front of them");
        refused(&|p| p.reef.angle_deg = 85.0, "up to 80");
        let bulge = |at_m, reach_m, width_m| {
            move |p: &mut PoolSpec| {
                p.reef.bulges = vec![Bulge {
                    at_m,
                    reach_m,
                    width_m,
                }];
            }
        };
        refused(&bulge(30.0, -5.0, 20.0), "both must be positive");
        refused(&bulge(30.0, 5.0, f64::NAN), "both must be positive");
        refused(&bulge(70.0, 5.0, 20.0), "outside the pool's width");
        refused(&bulge(30.0, 20.0, 10.0), "wider or shorter");
        refused(&bulge(0.0, 20.0, 60.0), "flat floor in front of them");
        refused(&|p| p.modules.delay_s = 1.0, "slower than the wave");
        // Its tallest wave, not its lowest, must be clear of breaking where it is made.
        refused(
            &|p| p.modules.taper = 0.4,
            "close to breaking where it is made",
        );
        refused(&|p| p.modules.taper = f64::NAN, "finite taper");
        // 12 modules of 5 m can turn the wave; 4 of 15 m make a second one.
        let turned = |count: usize| {
            move |p: &mut PoolSpec| {
                let delay_s = 60.0 / count as f64 * 0.5 / p.speed();
                p.modules = Modules {
                    count,
                    delay_s,
                    taper: 0.0,
                };
            }
        };
        refused(&turned(4), "second wave");
        let mut p = pool();
        turned(12)(&mut p);
        assert!(p.check().is_ok());
        refused(
            &|p| p.beach.as_mut().unwrap().width_m = 10.0,
            "sends it back",
        );
        refused(
            &|p| p.beach.as_mut().unwrap().width_m = 60.0,
            "over the reef's slope",
        );
        refused(
            &|p| p.beach.as_mut().unwrap().strength = 0.0,
            "must be positive",
        );
    }

    #[test]
    fn a_pool_file_is_read_back_and_a_misspelt_field_is_refused() {
        let dir = std::env::temp_dir().join(format!("wavesim-pool-spec-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("pool.json");
        let mut doc = serde_json::to_value(pool()).unwrap();
        std::fs::write(&path, doc.to_string()).unwrap();
        assert_eq!(PoolSpec::read(&path).unwrap(), pool());
        // A bulge is read back, and a reef without one does not write an empty list.
        assert!(doc["reef"].get("bulges").is_none());
        let mut bent = pool();
        bent.reef.bulges = vec![Bulge {
            at_m: 30.0,
            reach_m: 8.0,
            width_m: 20.0,
        }];
        std::fs::write(&path, serde_json::to_string(&bent).unwrap()).unwrap();
        assert_eq!(PoolSpec::read(&path).unwrap(), bent);
        // What has a default can be left out.
        doc["modules"].as_object_mut().unwrap().remove("delay_s");
        doc.as_object_mut().unwrap().remove("ride");
        std::fs::write(&path, doc.to_string()).unwrap();
        assert_eq!(PoolSpec::read(&path).unwrap(), pool());
        doc["modules"]["dellay_s"] = serde_json::json!(0.3);
        std::fs::write(&path, doc.to_string()).unwrap();
        let e = PoolSpec::read(&path).unwrap_err().to_string();
        assert!(e.contains("dellay_s"), "{e}");
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
