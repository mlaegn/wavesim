//! `wavesim slice`: one wave breaking over a floor, seen side-on, computed by the slice solver
//! (`waveslice`) and written for the viewer's side view.
//!
//! What breaks on what is the caller's: a [`Start`] is water with a wave on it. Here that is a
//! solitary wave ([`solitary`]), one hump on still water, a stand-in for one big wave of a set or
//! the single wave a pool's wave-maker sends: the published breaking computations use it because
//! its height alone defines it. It starts over flat water and runs onto a made-up floor, the same
//! wave on each, so the difference between how they break comes from the floor alone. A wave of a
//! swell over a real line of seabed comes from `ocean`. The run ends when the lip lands.

use std::panic::{AssertUnwindSafe, catch_unwind};
use std::path::PathBuf;
use std::time::Instant;

use waveio::{Curl, Landing, SliceWriter};
use waveslice::{Lip, Solitary, Tank, Tube};

use crate::approach::approach;
use crate::{Error, human};

pub(crate) const G: f64 = 9.81;
/// Steps timed before the run is estimated, and refused if it would take too long.
const CALIBRATION_STEPS: usize = 5;
/// How many more steps a run takes than its first steps' length and [`travel_time`] suggest, as
/// steps shorten while the wave shoals and its lip speeds up: measured on the steep case, 1083
/// steps where they suggested 347.
const SLOWDOWN: f64 = 3.1;

/// How many offshore depths of flat water a made-up floor starts with, the wave's crest over the
/// middle of it.
pub const FLAT: f64 = 15.0;

/// The made-up seabeds, all starting with fifteen depths of flat water for the wave to start
/// on, its crest seven and a half depths from the left wall.
#[derive(Clone, Copy, Debug, PartialEq)]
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
}

impl Case {
    pub fn name(&self) -> String {
        match self {
            Case::Gentle => "gentle".into(),
            Case::Steep => "steep".into(),
            Case::Reef => "reef".into(),
        }
    }

    /// The seabed as `(x, depth)` points, for water `depth` deep offshore.
    pub fn profile(&self, depth: f64) -> Vec<(f64, f64)> {
        let toe = FLAT * depth;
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
        }
        p
    }
}

#[derive(Clone, Debug)]
pub struct SliceOptions {
    /// Surface nodes no closer than this where the water is shallow, m.
    pub finest: f64,
    /// A frame every this many steps.
    pub frame_every: usize,
    pub out: PathBuf,
    /// Refuse a run estimated to take longer, and stop one that does, keeping what it has.
    pub max_wall_seconds: Option<f64>,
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

/// A floor as `(x, depth)` points, from offshore to the shore.
pub type Profile = Vec<(f64, f64)>;

/// The water a slice starts from: a wave already on it, over a floor.
pub struct Start {
    pub tank: Tank,
    pub profile: Profile,
    /// The wave's height above still water (for a wave of a swell, the swell's from crest to
    /// trough), m.
    pub height: f64,
    /// What the wave and the floor are, for the slice's header; the settings of the run join it.
    pub settings: serde_json::Value,
}

/// The depth of `profile` at `x`, straight between its points.
pub(crate) fn depth_at(profile: &[(f64, f64)], x: f64) -> f64 {
    let k = profile
        .partition_point(|p| p.0 <= x)
        .clamp(1, profile.len() - 1);
    let (a, b) = (profile[k - 1], profile[k]);
    a.1 + (b.1 - a.1) * ((x - a.0) / (b.0 - a.0)).clamp(0.0, 1.0)
}

/// The points of `p` that keep it within `tolerance` of the original (Ramer-Douglas-Peucker),
/// first and last kept: a metre-by-metre line of lidar, or a pool's floor along a wave's path, comes
/// down to the points that shape it.
pub(crate) fn simplify(p: &[(f64, f64)], tolerance: f64) -> Vec<(f64, f64)> {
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
    wave: &Solitary,
    profile: Vec<(f64, f64)>,
    finest: f64,
    depth: f64,
) -> Result<(Tank, Profile, serde_json::Value), Error> {
    let end = profile[profile.len() - 1].0;
    let still = |x: f64| depth_at(&profile, x);
    let c = wave.speed();
    // The main model's cells half the slice's finest node spacing.
    let cell = 0.5 * finest;
    let carried = approach(
        end,
        cell,
        &still,
        &|x| wave.eta(x),
        &|x| c * wave.eta(x) / (still(x) + wave.eta(x)),
        depth,
    )?;
    let start = (carried.crest - 7.5 * wave.depth).max(0.0);
    let mut cut = vec![(start, still(start))];
    cut.extend(profile.iter().copied().filter(|p| p.0 > start + 1e-9));
    let mut tank = Tank::shaped(
        G,
        &cut,
        finest,
        0.1 * wave.depth,
        &|x| carried.eta_at(x),
        &|xs| carried.potential(xs, &still),
    );
    tank.time = carried.time;
    let record = serde_json::json!({
        "depth": depth,
        "time": carried.time,
        "crest": carried.crest,
        "start": start,
        "cell": cell,
        "approach_steps": carried.steps,
    });
    Ok((tank, cut, record))
}

/// A solitary wave `height` high in water `depth` deep offshore, over a made-up floor: `profile`
/// as `(x, depth)` points with [`FLAT`] depths of flat water first, called `name`. With
/// `handoff_depth` the main model carries the wave until its crest is over water that deep, and
/// the slice starts there (see `crate::approach`); without, the slice runs it all the way.
pub fn solitary(
    name: &str,
    profile: Vec<(f64, f64)>,
    depth: f64,
    height: f64,
    finest: f64,
    handoff_depth: Option<f64>,
) -> Result<Start, Error> {
    if height <= 0.0 || height > 0.6 * depth {
        return Err(Error::Setup(format!(
            "a wave {height} m high in {depth} m of water: a solitary wave can be up to about 0.6 \
             of the depth"
        )));
    }
    let crest = 0.5 * FLAT * depth;
    let wave = Solitary {
        g: G,
        depth,
        height,
        crest,
    };
    let (tank, profile, handoff) = match handoff_depth {
        None => (
            Tank::over(&wave, &profile, finest),
            profile,
            serde_json::Value::Null,
        ),
        Some(to) => handed(&wave, profile, finest, to)?,
    };
    let settings = serde_json::json!({
        "case": name,
        "depth": depth,
        "height": height,
        "crest": crest,
        "wave": "solitary",
        "handoff": handoff,
    });
    Ok(Start {
        tank,
        profile,
        height,
        settings,
    })
}

/// Run one wave until its lip lands, it reaches the shallow wall, its lip stays in the air too
/// long to be falling, the time limit passes, or the computation fails, writing frames as it goes. A run its first steps say would take longer
/// than the limit is refused before anything is written.
pub fn run_slice(start: Start, opts: &SliceOptions) -> Result<SliceSummary, Error> {
    let Start {
        mut tank,
        profile,
        height,
        mut settings,
    } = start;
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
    let steps = travel_time(&profile, from.0, height) / mean_dt * SLOWDOWN;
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

    settings["g"] = serde_json::json!(G);
    settings["finest"] = serde_json::json!(opts.finest);
    settings["profile"] = serde_json::json!(profile);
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
            let lip = tank.lip();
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
                lip_roof: lip.map(|l| l.roof),
                lip_curtain: lip.map(|l| l.curtain),
            });
            out.write_frame(tank.time, &tank.surface, &speeds(&tank))?;
            // A lip that lands against the wall at the shallow end was shaped by the wall.
            let wall = profile[profile.len() - 1].0;
            if x > wall - 2.0 * height {
                break "landed against the wall, which shaped it: not a clean break".to_string();
            }
            break "landed".to_string();
        }
        // The wave has reached the shallow wall when the water there has risen by half its
        // height; it breaks well before that if it breaks at all.
        if tank.surface[tank.surface.len() - 1].1 > 0.5 * height {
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
    let Some(tank) = landed_tank(slice)? else {
        return Ok(None);
    };
    tank.tube().map(Some).ok_or_else(|| {
        Error::Setup(format!(
            "slice {} says its lip landed, but its last frame shows no landing",
            slice.header.name
        ))
    })
}

/// How thick a finished slice's lip was when it landed, measured again from its last frame: for
/// slices written before the lip's thickness was recorded. `None` if the lip never landed, or
/// closed too small a tube to have a roof (see [`Lip::of`]).
pub fn landed_lip(slice: &waveio::Slice) -> Result<Option<Lip>, Error> {
    Ok(landed_tank(slice)?.and_then(|t| t.lip()))
}

/// A tank holding a finished slice's last frame, the moment its lip landed; `None` if it never
/// landed. Only the surface's shape is kept: the potential is left at zero.
fn landed_tank(slice: &waveio::Slice) -> Result<Option<Tank>, Error> {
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
    Ok(Some(Tank::new(g, bed, 3, surface, vec![0.0; h.nodes])))
}

#[cfg(test)]
mod tests {
    use super::*;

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
            lip_roof: None,
            lip_curtain: None,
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
}
