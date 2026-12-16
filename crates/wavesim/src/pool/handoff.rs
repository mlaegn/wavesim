//! A pool's wave handed to the slice solver along its own path, for the tube a slice can see and a
//! depth-averaged run cannot: `wavesim slice --pool <run> --section <y>`.
//!
//! A finished pool run says where its wave broke on every row, and when its front arrived in every
//! cell. A wave travels across its front, so the slope of the arrival times is its heading, and
//! following it back from a break point gives the path the water there came along: straight down
//! the pool from the modules, then turning over the reef towards the depth lines. A slice is that
//! path straightened out, with the pool's own floor under it, and beyond the break point the
//! heading there, straight on across the shelf.
//!
//! The run's frames keep only the surface, and a slice needs the water's velocity too. So the pool
//! runs again from the start, exactly as before, until the crest passes a point on the path two
//! depths short of the reef's foot, on the flat floor (or a depth given; see [`BEFORE_FOOT`]). The surface and the velocity along the path, sampled there, start the slice
//! (see `crate::approach`), and the crest at the hand-off must match the first run's, or the run was
//! made by something else.
//!
//! What a straightened path leaves out: the crest's spreading or gathering on the way from the
//! hand-off to the break, and the peel. Both are small here, and the second is in
//! docs/pool/plan.md.

use std::path::Path;
use std::time::Instant;

use wavecore::{GHOST, Grid, State};
use waveio::RunHeader;
use waveslice::Tank;

use super::metrics::BreakPoint;
use super::run::pool_solver;
use super::spec::PoolSpec;
use crate::approach::{Approach, interpolate};
use crate::run::wall_seconds;
use crate::slice::{G, Start, simplify};
use crate::{Error, human, setup};

/// How far around a point the arrival times are fitted for the heading there, in cells: as the
/// break line's own fit ([`super::metrics`]), three either way.
const HEADING_CELLS: f64 = 3.0;

/// How much water a slice needs behind the crest it is handed, in still-water depths where the
/// wave was made: as for a solitary wave handed over on a made-up floor (`crate::slice`).
const BEHIND_DEPTHS: f64 = 7.5;

/// How far a slice runs on past the top of the reef, in still-water depths where the wave was
/// made: as on the made-up pool floors, whose lips all landed well short of the wall.
const SHELF_DEPTHS: f64 = 6.0;

/// How far short of the reef's foot the crest is handed over, in still-water depths where the wave
/// was made. At the foot itself the depth-averaged model, whose dispersion is a flat floor's, raises
/// the surface by 8% within a metre where the floor turns up 1 in 6, over water that hardly moves:
/// handed over there, the slice's crest stood on that bump with the water under it half as fast as
/// under a solitary wave as tall. Half a depth short of the foot the bump was still ahead of it;
/// one depth short the water under the crest was within 1% of a solitary wave's, two within 0.3%.
pub const BEFORE_FOOT: f64 = 2.0;

/// The surface ahead of the handed crest may stand at most this share higher than it, or the
/// crest is not the wave's.
const HIGHER_AHEAD: f64 = 0.01;

/// The crest at the hand-off must be within this share of the first run's crest there.
const SAME_RUN: f64 = 0.03;

/// The crest is handed over once the surface at the hand-off point has risen above this share of
/// the wave's height and fallen again.
const CREST_SHARE: f64 = 0.5;

/// Which section of a finished pool run to slice.
#[derive(Clone, Copy, Debug)]
pub struct Section {
    /// The row of the break line, by its distance across the pool, m.
    pub y: f64,
    /// Hand the wave over where its crest passes water this deep on the path, m; `None` for
    /// [`BEFORE_FOOT`] depths short of the reef's foot.
    pub handoff_depth: Option<f64>,
}

/// How the pool runs again up to the hand-off.
#[derive(Clone, Copy, Debug)]
pub struct SectionOptions {
    /// Only for the time estimate, as for `wavesim pool`.
    pub threads: usize,
    pub background: bool,
    /// Refuse a run up to the hand-off estimated to take longer than this.
    pub max_wall_seconds: Option<f64>,
}

/// What a section was cut from, and where.
#[derive(Clone, Debug)]
pub struct Cut {
    pub spec: PoolSpec,
    /// The first run's break point on the section's row.
    pub break_point: BreakPoint,
    /// The heading there, and where the slice begins, degrees from `+x` towards `+y`. (Right at
    /// the reef's foot the heading is a few degrees off both, over a few metres: water the ramp
    /// sends back raises the surface there before the front arrives.)
    pub heading_deg: f64,
    pub heading_start_deg: f64,
    /// Along the slice, m: where the break point is, the reef's foot, and the hand-off point.
    pub break_at: f64,
    pub foot_at: f64,
    pub handoff_at: f64,
    /// The hand-off point in the pool, and the still-water depth there.
    pub handoff_xy: (f64, f64),
    pub handoff_depth: f64,
    /// The crest there when handed over, and the first run's, m.
    pub crest: f64,
    pub run_crest: f64,
    /// When it was handed over, and the clock seconds the pool took to get there again.
    pub time: f64,
    pub wall_seconds: f64,
}

/// A wave's path: points in the pool, a step apart, and the heading at each, a unit vector.
#[derive(Clone, Debug)]
pub(crate) struct Ray {
    pub points: Vec<(f64, f64)>,
    pub heading: Vec<(f64, f64)>,
}

/// The heading of the front at `(x, y)`: the direction the arrival times grow fastest in, from a
/// plane fitted to them over `reach` metres. `None` where too few cells around have a time, or
/// they all have the same one.
pub(crate) fn heading(
    grid: &Grid,
    arrival: &[f64],
    (x, y): (f64, f64),
    reach: f64,
) -> Option<(f64, f64)> {
    let (dx, dy) = (grid.dx, grid.dy);
    let (ci, cj) = (
        (x / dx - 0.5).round() as isize,
        (y / dy - 0.5).round() as isize,
    );
    let (ri, rj) = ((reach / dx).ceil() as isize, (reach / dy).ceil() as isize);
    let (mut n, mut su, mut sv, mut st) = (0.0, 0.0, 0.0, 0.0);
    let (mut suu, mut suv, mut svv, mut sut, mut svt) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for j in (cj - rj).max(0)..=(cj + rj).min(grid.ny as isize - 1) {
        for i in (ci - ri).max(0)..=(ci + ri).min(grid.nx as isize - 1) {
            let (u, v) = ((i as f64 + 0.5) * dx - x, (j as f64 + 0.5) * dy - y);
            let t = arrival[j as usize * grid.nx + i as usize];
            if u.hypot(v) > reach + 1e-9 || !t.is_finite() {
                continue;
            }
            (n, su, sv, st) = (n + 1.0, su + u, sv + v, st + t);
            (suu, suv, svv, sut, svt) = (
                suu + u * u,
                suv + u * v,
                svv + v * v,
                sut + u * t,
                svt + v * t,
            );
        }
    }
    if n < 4.0 {
        return None;
    }
    // About the means: the plane's slopes from the two-by-two normal equations.
    let (cuu, cuv, cvv) = (suu - su * su / n, suv - su * sv / n, svv - sv * sv / n);
    let (cut, cvt) = (sut - su * st / n, svt - sv * st / n);
    let det = cuu * cvv - cuv * cuv;
    if det <= 1e-12 * (cuu * cvv).max(1e-30) {
        return None;
    }
    let (a, b) = ((cvv * cut - cuv * cvt) / det, (cuu * cvt - cuv * cut) / det);
    let size = a.hypot(b);
    (size > 0.0 && size.is_finite()).then(|| (a / size, b / size))
}

/// The path that ends at `to`, followed back against the heading in steps of `step` (the midpoint
/// rule), and the heading at each point: first `to`, then back, until the path reaches `from_x`,
/// leaves the grid, or has no heading.
pub(crate) fn trace_back(
    grid: &Grid,
    arrival: &[f64],
    to: (f64, f64),
    step: f64,
    from_x: f64,
) -> Ray {
    let reach = HEADING_CELLS * grid.dx.max(grid.dy);
    let (w, h) = (grid.nx as f64 * grid.dx, grid.ny as f64 * grid.dy);
    let inside = |(x, y): (f64, f64)| x >= from_x && x <= w && (0.0..=h).contains(&y);
    let at = |p| heading(grid, arrival, p, reach);
    let mut path = Ray {
        points: Vec::new(),
        heading: Vec::new(),
    };
    let mut p = to;
    let Some(mut d) = at(p) else {
        return path;
    };
    loop {
        path.points.push(p);
        path.heading.push(d);
        let half = (p.0 - 0.5 * step * d.0, p.1 - 0.5 * step * d.1);
        let Some(mid) = at(half) else { break };
        let next = (p.0 - step * mid.0, p.1 - step * mid.1);
        let Some(there) = at(next) else { break };
        if !inside(next) || path.points.len() > 100_000 {
            break;
        }
        (p, d) = (next, there);
    }
    path
}

/// `field` of the state's interior cells at `(x, y)`, straight between cell centres, held at the
/// edges.
fn sample(grid: &Grid, field: &dyn Fn(usize) -> f64, (x, y): (f64, f64)) -> f64 {
    let along = |at: f64, d: f64, n: usize| {
        let f = (at / d - 0.5).clamp(0.0, (n - 1) as f64);
        let lo = (f.floor() as usize).min(n.saturating_sub(2));
        (lo, f - lo as f64)
    };
    let ((i, wx), (j, wy)) = (along(x, grid.dx, grid.nx), along(y, grid.dy, grid.ny));
    let (i1, j1) = ((i + 1).min(grid.nx - 1), (j + 1).min(grid.ny - 1));
    let k = |i: usize, j: usize| field(grid.idx(GHOST + i, GHOST + j));
    (1.0 - wy) * ((1.0 - wx) * k(i, j) + wx * k(i1, j))
        + wy * ((1.0 - wx) * k(i, j1) + wx * k(i1, j1))
}

/// A per-cell field of a run's statistics (interior cells, `y` outer) at the cell holding `(x, y)`.
fn cell_of(grid: &Grid, field: &[f64], (x, y): (f64, f64)) -> f64 {
    let i = ((x / grid.dx).floor().max(0.0) as usize).min(grid.nx - 1);
    let j = ((y / grid.dy).floor().max(0.0) as usize).min(grid.ny - 1);
    field[j * grid.nx + i]
}

/// The slice solver's start for one section of the finished pool run in `dir`: the wave on the
/// row `section.y`, along its own path, handed over as its crest passes [`BEFORE_FOOT`] depths
/// short of the reef's foot there (or `section.handoff_depth`), over the pool's floor along the path, on surface nodes no closer than
/// `finest`.
pub fn section(
    dir: &Path,
    section: Section,
    finest: f64,
    opts: &SectionOptions,
) -> Result<(Start, Cut), Error> {
    let wrong = |why: String| setup(format!("{}: {why}", dir.display()));
    let header = RunHeader::read(dir)?;
    let (Some(pool), Some(spec)) = (&header.pool, header.waves.get("pool_spec")) else {
        return Err(wrong("not a pool run (`wavesim pool` writes one)".into()));
    };
    let spec: PoolSpec = serde_json::from_value(spec.clone())
        .map_err(|e| wrong(format!("its pool is not one this wavesim reads: {e}")))?;
    spec.check()?;
    let line: Vec<Option<BreakPoint>> = serde_json::from_value(pool["break_line"].clone())
        .map_err(|e| wrong(format!("its break line is not one this wavesim reads: {e}")))?;
    let stats = header.read_stats(dir)?.unwrap_or_default();
    let stat = |name: &str| -> Result<Vec<f64>, Error> {
        let cells = header.nx * header.ny;
        let fields = header
            .stats
            .as_ref()
            .map(|s| s.fields.clone())
            .unwrap_or_default();
        let f = fields
            .iter()
            .position(|n| n == name)
            .ok_or_else(|| wrong(format!("the run kept no `{name}` field")))?;
        Ok(stats[f * cells..(f + 1) * cells]
            .iter()
            .map(|&v| f64::from(v))
            .collect())
    };
    let (arrival, steep, crest) = (stat("arrival")?, stat("steep")?, stat("crest")?);

    let (bed, solver) = pool_solver(&spec);
    let grid = bed.grid();
    if (grid.nx, grid.ny) != (header.nx, header.ny) {
        return Err(wrong("its grid is not its pool's".into()));
    }
    if !(0.0..spec.width_m).contains(&section.y) {
        return Err(setup(format!(
            "a section at y = {} m: the pool is {} m across",
            section.y, spec.width_m
        )));
    }
    let row = ((section.y / grid.dy) as usize).min(grid.ny - 1);
    let p = line.get(row).copied().flatten().ok_or_else(|| {
        setup(format!(
            "the wave does not break on the row at y = {} m",
            section.y
        ))
    })?;

    // The path: back from the break point to the modules' near field, then on from it.
    let step = 0.5 * grid.dx.min(grid.dy);
    let from_x = spec.settings().from_x_m;
    let back = trace_back(&grid, &arrival, (p.x_m, p.y_m), step, from_x);
    let Some(&ahead) = back.heading.first() else {
        return Err(setup(format!(
            "the wave's front has no heading at its break point ({:.1}, {:.1}) m",
            p.x_m, p.y_m
        )));
    };
    let depth = |q: (f64, f64)| spec.depth_at(q.0, q.1);
    let shelf = spec.shelf();
    let mut points: Vec<(f64, f64)> = back.points.iter().rev().copied().collect();
    let mut headings: Vec<(f64, f64)> = back.heading.iter().rev().copied().collect();
    let at_break = points.len() - 1;
    let mut on = 0.0;
    let mut q = (p.x_m, p.y_m);
    while on < SHELF_DEPTHS * spec.depth_m {
        q = (q.0 + step * ahead.0, q.1 + step * ahead.1);
        if depth(q) <= shelf + 1e-6 {
            on += step;
        }
        points.push(q);
        headings.push(ahead);
        if points.len() > 1_000_000 {
            return Err(setup(
                "the path beyond the break point never reaches the shelf",
            ));
        }
    }
    let depths: Vec<f64> = points.iter().map(|&q| depth(q)).collect();
    let along: Vec<f64> = (0..points.len()).map(|k| k as f64 * step).collect();

    // The hand-off point: going back from the break point, the first point as deep as asked, or
    // [`BEFORE_FOOT`] depths short of the foot of the reef.
    let wanted = section.handoff_depth.unwrap_or(spec.depth_m - 1e-6);
    if !(wanted > p.depth_m && wanted <= spec.depth_m + 1e-9) {
        return Err(setup(format!(
            "a hand-off in {wanted} m of water: it must be deeper than the break point's {:.2} m, \
             and no deeper than the pool's {} m",
            p.depth_m, spec.depth_m
        )));
    }
    let at_foot = (0..=at_break)
        .rev()
        .find(|&k| depths[k] >= wanted)
        .ok_or_else(|| {
            setup(format!(
                "the wave's path never reaches water {wanted} m deep behind its break point"
            ))
        })?;
    let before = match section.handoff_depth {
        Some(_) => 0,
        None => (BEFORE_FOOT * spec.depth_m / step).round() as usize,
    };
    let at_handoff = at_foot.checked_sub(before).ok_or_else(|| {
        setup("the wave's path does not reach far enough back from the reef's foot")
    })?;
    let first = along[at_handoff] - BEHIND_DEPTHS * spec.depth_m;
    if first < 0.0 {
        return Err(setup(format!(
            "behind the hand-off point the wave's path reaches only {:.0} m back before the \
             modules' own bump, and a slice needs {:.0} m of water behind the crest; hand off on \
             the reef (a shallower --handoff-depth), or cut a section further from the point",
            along[at_handoff],
            BEHIND_DEPTHS * spec.depth_m
        )));
    }
    let begin = (first / step).floor() as usize;
    let h_xy = points[at_handoff];

    // The pool again, up to the hand-off.
    let latest = cell_of(&grid, &arrival, h_xy) + 10.0;
    if !latest.is_finite() {
        return Err(setup(
            "the first run's wave never reached the hand-off point",
        ));
    }
    let estimate = wall_seconds(&bed, 0.0, latest, true, opts.threads, opts.background);
    if let Some(limit) = opts.max_wall_seconds
        && estimate > limit
    {
        return Err(setup(format!(
            "running the pool again to the hand-off would take about {}, more than its limit of {}",
            human(estimate),
            human(limit)
        )));
    }
    let clock = Instant::now();
    let mut s = State::lake_at_rest(&grid, &solver.bed, 0.0);
    let b = &solver.bed.b;
    let surface = |s: &State, q| sample(&grid, &|k| s.h[k] + b[k], q);
    let mut history = [0.0_f64; 3];
    let mut steps = 0;
    loop {
        let dt = solver.stable_dt(&s);
        if !(dt.is_finite() && dt > 0.0) || s.time > latest.min(spec.max_duration_s) {
            return Err(Error::Unstable {
                time: s.time,
                what: "the pool, run again, sent no crest past the hand-off point".into(),
            });
        }
        solver.step(&mut s, dt);
        steps += 1;
        history = [history[1], history[2], surface(&s, h_xy)];
        let [a, top, c] = history;
        if top > a && c < top && top > CREST_SHARE * spec.wave.height_m {
            break;
        }
    }
    let wall = clock.elapsed().as_secs_f64();

    // What it handed over: the surface, and the velocity along the path.
    let range = begin..points.len();
    let eta: Vec<f64> = range.clone().map(|k| surface(&s, points[k])).collect();
    let ubar: Vec<f64> = range
        .clone()
        .map(|k| {
            let depth = sample(&grid, &|n| s.h[n], points[k]);
            if depth <= 1e-3 {
                return 0.0;
            }
            let (hu, hv) = (
                sample(&grid, &|n| s.hu[n], points[k]),
                sample(&grid, &|n| s.hv[n], points[k]),
            );
            (hu * headings[k].0 + hv * headings[k].1) / depth
        })
        .collect();
    let x: Vec<f64> = range.clone().map(|k| along[k]).collect();
    let wave = Approach {
        time: s.time,
        x,
        eta,
        ubar,
        crest: along[at_handoff],
        steps,
    };
    let still = |at: f64| interpolate(&along, &depths, at);
    let crest_now = wave.eta_at(wave.crest);
    let run_crest = cell_of(&grid, &crest, h_xy);
    let apart = (crest_now / run_crest - 1.0).abs();
    if apart.is_nan() || apart > SAME_RUN {
        return Err(wrong(format!(
            "run again, its crest at the hand-off point is {crest_now:.3} m, and the run's own was \
             {run_crest:.3} m: the run was made by another version of wavesim; run the pool again"
        )));
    }
    let ahead_top = (at_handoff - begin..wave.x.len())
        .map(|k| wave.eta[k])
        .fold(f64::MIN, f64::max);
    if ahead_top > (1.0 + HIGHER_AHEAD) * crest_now {
        return Err(setup(format!(
            "at the hand-off the surface ahead of the crest stands {ahead_top:.2} m high, above the \
             crest's {crest_now:.2} m: the depth-averaged model raises it where the floor turns up, \
             and the slice would start from that; hand off further back"
        )));
    }
    // As for a wave saved by a 2D run of the sea: handed over before a breaking switch would act.
    let onset = wavecore::Breaking::default().eta_ratio.0;
    let share = crest_now / (still(wave.crest) + crest_now);
    if share > onset {
        return Err(setup(format!(
            "the crest at the hand-off is {share:.2} of the total depth beneath it, past {onset:.2}; \
             hand off in deeper water"
        )));
    }
    if let Some(k) = (begin..=at_handoff).find(|&k| {
        let t = cell_of(&grid, &steep, points[k]);
        t.is_finite() && t <= s.time
    }) {
        return Err(setup(format!(
            "the wave was already steep at ({:.1}, {:.1}) m on its path, behind the hand-off \
             point: a slice would start from a breaking wave",
            points[k].0, points[k].1
        )));
    }

    let raw: Vec<(f64, f64)> = range.clone().map(|k| (along[k], depths[k])).collect();
    let cut = simplify(&raw, 0.01);
    let mut tank = Tank::shaped(
        G,
        &cut,
        finest,
        0.1 * spec.depth_m,
        &|at| wave.eta_at(at),
        &|xs| wave.potential(xs, &still),
    );
    tank.time = wave.time;

    let degrees = |d: (f64, f64)| d.1.atan2(d.0).to_degrees();
    let cut_from = Cut {
        break_point: p,
        heading_deg: degrees(ahead),
        heading_start_deg: degrees(headings[begin]),
        break_at: along[at_break],
        foot_at: along[at_foot],
        handoff_at: wave.crest,
        handoff_xy: h_xy,
        handoff_depth: still(wave.crest),
        crest: crest_now,
        run_crest,
        time: wave.time,
        wall_seconds: wall,
        spec,
    };
    let every = (1.0 / step).round().max(1.0) as usize;
    let path: Vec<[f64; 2]> = range
        .clone()
        .step_by(every)
        .map(|k| [points[k].0, points[k].1])
        .collect();
    let settings = serde_json::json!({
        "case": "pool",
        "pool": cut_from.spec.name,
        "depth": cut_from.spec.depth_m,
        "height": cut_from.spec.wave.height_m,
        "wave": "pool",
        "section": {
            "run": dir.display().to_string(),
            "y": section.y,
            "break_point": cut_from.break_point,
            "break_at": cut_from.break_at,
            "foot_at": cut_from.foot_at,
            "heading_deg": cut_from.heading_deg,
            "heading_start_deg": cut_from.heading_start_deg,
            "path_every_m": every as f64 * step,
            "path": path,
        },
        "handoff": {
            "from": "the pool run again",
            "depth": cut_from.handoff_depth,
            "time": cut_from.time,
            "crest": cut_from.handoff_at,
            "point": [h_xy.0, h_xy.1],
            "crest_height": crest_now,
            "run_crest_height": run_crest,
            "crest_over_depth": crest_now / still(wave.crest),
            "start": cut[0].0,
            "cell": grid.dx,
            "approach_steps": steps,
        },
    });
    let start = Start {
        tank,
        profile: cut,
        height: cut_from.spec.wave.height_m,
        settings,
    };
    Ok((start, cut_from))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Arrival times on a grid, from `t(x, y)`, NaN where it says.
    fn field(grid: &Grid, t: impl Fn(f64, f64) -> f64) -> Vec<f64> {
        (0..grid.ny)
            .flat_map(|j| (0..grid.nx).map(move |i| (i, j)))
            .map(|(i, j)| t((i as f64 + 0.5) * grid.dx, (j as f64 + 0.5) * grid.dy))
            .collect()
    }

    #[test]
    fn a_straight_front_s_path_is_a_straight_line_across_it() {
        let grid = Grid::new(200, 120, 0.5, 0.5);
        let (angle, c) = (25f64.to_radians(), 7.0);
        let t = field(&grid, |x, y| (x * angle.cos() + y * angle.sin()) / c);
        let d = heading(&grid, &t, (50.0, 30.0), 1.5).unwrap();
        assert!((d.0 - angle.cos()).abs() < 1e-9 && (d.1 - angle.sin()).abs() < 1e-9);
        let path = trace_back(&grid, &t, (80.0, 50.0), 0.25, 10.0);
        let last = *path.points.last().unwrap();
        // Back down the heading, to x = 10 m or the edge y = 0, whichever comes first.
        let gone = (80.0 - last.0).hypot(50.0 - last.1);
        assert!((gone - (path.points.len() - 1) as f64 * 0.25).abs() < 1e-6);
        for &(x, y) in &path.points {
            let off = (x - 80.0) * angle.sin() - (y - 50.0) * angle.cos();
            assert!(off.abs() < 1e-6, "{off} m off the line");
        }
        assert!(last.0 < 10.25 || last.1 < 0.25, "{last:?}");
        // Cells it never reached have no time; a path does not start there.
        let none = field(&grid, |_, _| f64::NAN);
        assert!(
            trace_back(&grid, &none, (80.0, 50.0), 0.25, 10.0)
                .points
                .is_empty()
        );
    }

    #[test]
    fn a_ring_s_paths_run_back_to_its_centre() {
        let grid = Grid::new(240, 240, 0.5, 0.5);
        let t = field(&grid, |x, y| (x - 20.0).hypot(y - 30.0) / 5.0);
        let path = trace_back(&grid, &t, (90.0, 80.0), 0.25, 0.0);
        // Straight back towards the centre, to within the fit's reach of it, where the times
        // stop being a plane.
        for &(x, y) in path
            .points
            .iter()
            .take_while(|p| (p.0 - 20.0).hypot(p.1 - 30.0) > 5.0)
        {
            let off = ((x - 20.0) * 50.0 - (y - 30.0) * 70.0) / 70.0f64.hypot(50.0);
            assert!(off.abs() < 0.01, "{off} m off the ray at ({x:.1}, {y:.1})");
        }
        let last = *path.points.last().unwrap();
        assert!((last.0 - 20.0).hypot(last.1 - 30.0) < 2.0, "{last:?}");
    }

    #[test]
    fn a_field_is_sampled_straight_between_cell_centres() {
        let grid = Grid::new(4, 3, 1.0, 2.0);
        let value = |k: usize| {
            let (i, j) = (k % grid.width() - GHOST, k / grid.width() - GHOST);
            (i as f64 + 0.5) + 10.0 * (j as f64 + 1.0)
        };
        // A plane, x + 5 y + 5, so exactly that between centres, and held past the edges.
        assert!((sample(&grid, &value, (1.5, 3.0)) - (1.5 + 15.0 + 5.0)).abs() < 1e-12);
        assert!((sample(&grid, &value, (2.25, 1.0)) - (2.25 + 10.0)).abs() < 1e-12);
        assert!((sample(&grid, &value, (0.0, 0.0)) - (0.5 + 10.0)).abs() < 1e-12);
        assert!((sample(&grid, &value, (9.0, 9.0)) - (3.5 + 30.0)).abs() < 1e-12);
    }
}
