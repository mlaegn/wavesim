//! Where a pool's wave breaks, how fast the break runs along it, and how long a ride that makes.
//!
//! Pure functions of what one wave left in every cell ([`Passage`], from [`crate::Fronts`]). `x`
//! runs across the pool towards the beach and `y` along it, so the wave crosses each row once and
//! breaks there at most once. Still water is at zero.

use serde::{Deserialize, Serialize};
use wavecore::Grid;

/// One wave's passage, per interior cell (row-major, `y` outer), as [`crate::Fronts`] records it.
/// NaN where the wave has not been, or was never steep.
#[derive(Clone, Copy)]
pub struct Passage<'a> {
    pub grid: Grid,
    /// The floor, metres above still water.
    pub bed: &'a [f32],
    /// When the front arrived, s.
    pub arrival: &'a [f64],
    /// When the front first got steep, s.
    pub steep: &'a [f64],
    /// The wave's highest surface, metres above still water.
    pub crest: &'a [f64],
}

/// What counts as a break and as a ride. The last three are conventions, not physics.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct Settings {
    /// Depth where the wave is made, m, and its height there, m.
    pub depth_m: f64,
    pub height_m: f64,
    /// Breaks are looked for past this `x`, m: the wave-makers' own bump is not a wave.
    pub from_x_m: f64,
    /// How much of the break line a peel speed is taken over, m.
    pub window_m: f64,
    /// The lowest and the fastest wave that can be ridden, m and m/s.
    pub min_height_m: f64,
    pub max_speed_ms: f64,
    /// The shortest ride worth a surfer of its own, m.
    pub min_ride_m: f64,
}

impl Settings {
    /// The default conventions, for a wave `height` tall made in water `depth` deep.
    pub fn new(depth: f64, height: f64) -> Self {
        Self {
            depth_m: depth,
            height_m: height,
            from_x_m: 0.0,
            window_m: 10.0,
            min_height_m: 0.6,
            max_speed_ms: 10.0,
            min_ride_m: 30.0,
        }
    }
}

/// Where the wave breaks on one row, and how the break runs on from there.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct BreakPoint {
    pub x_m: f64,
    pub y_m: f64,
    pub t_s: f64,
    /// Of still water.
    pub depth_m: f64,
    /// The crest above still water; `None` if the wave never rose by the arrival mark there.
    pub height_m: Option<f64>,
    /// Arc length from the start of this unbroken stretch of the break line.
    pub along_m: f64,
    /// How fast the break runs along its line, positive towards +y. `None` where it breaks all at
    /// once (faster than [`ALL_AT_ONCE`]), or where the stretch is too short to tell.
    pub peel_speed_ms: Option<f64>,
    /// Between the wave's front and the break line: 0 breaks all at once, 90 never peels.
    pub peel_angle_deg: Option<f64>,
    /// How fast the front moves there, across itself.
    pub front_speed_ms: Option<f64>,
}

/// A stretch of the break line that can be ridden, in the direction the break runs.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct Ride {
    /// Where it starts and ends, `(x, y)`.
    pub from_m: (f64, f64),
    pub to_m: (f64, f64),
    pub length_m: f64,
    pub duration_s: f64,
    /// Mean height of the crest along it.
    pub height_m: f64,
}

/// What one wave gives a surfer.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Metrics {
    /// One entry per row, `None` where the wave does not break.
    pub break_line: Vec<Option<BreakPoint>>,
    /// Every stretch that can be ridden, the longest first.
    pub rides: Vec<Ride>,
    /// Rides of at least the shortest length worth a surfer.
    pub riders: usize,
}

/// A break running faster than this along its line, m/s, has closed out: it breaks all at once.
pub const ALL_AT_ONCE: f64 = 1000.0;

/// Fewest rows a speed is fitted to.
const MIN_ROWS: usize = 3;

/// How many cells either side of the break point the front's direction and speed are fitted over.
const FRONT_CELLS: usize = 3;

pub fn metrics(wave: &Passage, set: &Settings) -> Metrics {
    let (dx, dy) = (wave.grid.dx, wave.grid.dy);
    let found: Vec<Option<(usize, usize)>> = (0..wave.grid.ny)
        .map(|j| break_cell(wave, set, j).map(|i| (i, j)))
        .collect();
    let mut break_line = vec![None; found.len()];
    let mut rides = Vec::new();
    for stretch in stretches(&found, dx, 0.5 * set.window_m) {
        let line: Vec<Seen> = stretch
            .iter()
            .map(|&(i, j)| Seen {
                x: (i as f64 + 0.5) * dx,
                y: (j as f64 + 0.5) * dy,
                t: wave.steep[j * wave.grid.nx + i],
            })
            .collect();
        let runs: Vec<Option<Run>> = (0..line.len())
            .map(|n| run_at(&line, n, set.window_m))
            .collect();
        let mut along = 0.0;
        let mut points = Vec::with_capacity(line.len());
        for (n, &(i, j)) in stretch.iter().enumerate() {
            if n > 0 {
                along += step(&runs, &line, n).0;
            }
            points.push(break_point(wave, (i, j), line[n], runs[n], along));
        }
        rides.extend(rides_along(&points, &runs, &line, set));
        for (&(_, j), point) in stretch.iter().zip(points) {
            break_line[j] = Some(point);
        }
    }
    rides.sort_by(|a, b| b.length_m.total_cmp(&a.length_m));
    Metrics {
        break_line,
        riders: rides
            .iter()
            .filter(|r| r.length_m >= set.min_ride_m)
            .count(),
        rides,
    }
}

/// The column where the front on row `j` first gets steep, in water.
fn break_cell(wave: &Passage, set: &Settings, j: usize) -> Option<usize> {
    let nx = wave.grid.nx;
    (0..nx)
        .filter(|&i| {
            (i as f64 + 0.5) * wave.grid.dx >= set.from_x_m
                && wave.bed[j * nx + i] < 0.0
                && wave.steep[j * nx + i].is_finite()
        })
        .min_by(|&a, &b| wave.steep[j * nx + a].total_cmp(&wave.steep[j * nx + b]))
}

/// The break line's unbroken stretches: rows next to each other whose break points lie within
/// `jump` metres of each other in `x`.
fn stretches(found: &[Option<(usize, usize)>], dx: f64, jump: f64) -> Vec<Vec<(usize, usize)>> {
    let mut all: Vec<Vec<(usize, usize)>> = Vec::new();
    let mut last: Option<usize> = None;
    for cell in found {
        if let &Some((i, j)) = cell {
            match last {
                Some(was) if was.abs_diff(i) as f64 * dx <= jump => {
                    all.last_mut().expect("a stretch is open").push((i, j));
                }
                _ => all.push(vec![(i, j)]),
            }
        }
        last = cell.map(|(i, _)| i);
    }
    all
}

/// A break point as it was read off the grid.
#[derive(Clone, Copy)]
struct Seen {
    x: f64,
    y: f64,
    t: f64,
}

/// How the break line runs at a point, per metre of `y`: its `x`, and its time.
#[derive(Clone, Copy)]
struct Run {
    x: f64,
    t: f64,
}

impl Run {
    /// Metres along the line per metre of `y`.
    fn stretch(self) -> f64 {
        self.x.hypot(1.0)
    }

    /// Seconds per metre along the line.
    fn slowness(self) -> f64 {
        self.t / self.stretch()
    }
}

/// The break line at point `n`, fitted over `window` metres of it. Break points sit on cells, so
/// a slope between neighbours means nothing and only a fit does.
///
/// The window is centred on the point unless the line to one side of it is far straighter in time:
/// where a peeling wave closes out, the peel is measured up to the corner and not across it.
fn run_at(line: &[Seen], n: usize, window: f64) -> Option<Run> {
    let within =
        |reach: f64, m: usize| (line[m].x - line[n].x).hypot(line[m].y - line[n].y) <= reach + 1e-9;
    let back = |reach: f64| (0..n).rev().take_while(|&m| within(reach, m)).count();
    let ahead = |reach: f64| {
        (n + 1..line.len())
            .take_while(|&m| within(reach, m))
            .count()
    };
    let half = 0.5 * window;
    let centred = fit(&line[n - back(half)..=n + ahead(half)]);
    let aside = [
        fit(&line[n - back(window)..=n]),
        fit(&line[n..=n + ahead(window)]),
    ];
    let best = aside
        .into_iter()
        .flatten()
        .min_by(|a, b| a.1.total_cmp(&b.1));
    match (centred, best) {
        (Some(c), Some(b)) if b.1 < 0.5 * c.1 && c.1 > 1e-9 => Some(b.0),
        (Some(c), _) => Some(c.0),
        (None, b) => b.map(|b| b.0),
    }
}

/// Least-squares lines through `x` and `t` against `y`, and the root mean square that `t` is off.
fn fit(points: &[Seen]) -> Option<(Run, f64)> {
    if points.len() < MIN_ROWS {
        return None;
    }
    let n = points.len() as f64;
    let mean = |of: fn(&Seen) -> f64| points.iter().map(of).sum::<f64>() / n;
    let (x, y, t) = (mean(|p| p.x), mean(|p| p.y), mean(|p| p.t));
    let spread: f64 = points.iter().map(|p| (p.y - y).powi(2)).sum();
    let slope =
        |of: &dyn Fn(&Seen) -> f64| points.iter().map(|p| (p.y - y) * of(p)).sum::<f64>() / spread;
    let run = Run {
        x: slope(&|p| p.x - x),
        t: slope(&|p| p.t - t),
    };
    let off = points
        .iter()
        .map(|p| (p.t - t - run.t * (p.y - y)).powi(2))
        .sum::<f64>();
    Some((run, (off / n).sqrt()))
}

/// The length of the break line from point `n - 1` to `n`, and the time the break takes over it.
fn step(runs: &[Option<Run>], line: &[Seen], n: usize) -> (f64, f64) {
    let dy = line[n].y - line[n - 1].y;
    match (runs[n - 1], runs[n]) {
        (Some(a), Some(b)) => (
            0.5 * (a.stretch() + b.stretch()) * dy,
            0.5 * (a.t + b.t).abs() * dy,
        ),
        // Too short a stretch for a fit: straight from one to the next.
        _ => (
            (line[n].x - line[n - 1].x).hypot(dy),
            (line[n].t - line[n - 1].t).abs(),
        ),
    }
}

fn break_point(
    wave: &Passage,
    (i, j): (usize, usize),
    at: Seen,
    run: Option<Run>,
    along: f64,
) -> BreakPoint {
    let n = j * wave.grid.nx + i;
    let front = front_at(wave, i, j);
    BreakPoint {
        x_m: at.x,
        y_m: at.y,
        t_s: at.t,
        depth_m: -f64::from(wave.bed[n]),
        height_m: Some(wave.crest[n]).filter(|h| h.is_finite()),
        along_m: along,
        peel_speed_ms: run
            .map(|r| 1.0 / r.slowness())
            .filter(|v| v.abs() < ALL_AT_ONCE),
        peel_angle_deg: front.zip(run).map(|((tx, ty), r)| {
            let across = (tx * r.x + ty).abs() / (tx.hypot(ty) * r.stretch());
            across.min(1.0).asin().to_degrees()
        }),
        front_speed_ms: front.map(|(tx, ty)| 1.0 / tx.hypot(ty)),
    }
}

/// The arrival time's gradient around a cell, s/m: it points where the front is going, and is one
/// over its speed. From the plane that fits the cells around best.
fn front_at(wave: &Passage, i: usize, j: usize) -> Option<(f64, f64)> {
    let g = wave.grid;
    let near = |c: usize, n: usize| c.saturating_sub(FRONT_CELLS)..(c + FRONT_CELLS + 1).min(n);
    let cells: Vec<[f64; 3]> = near(j, g.ny)
        .flat_map(|m| near(i, g.nx).map(move |l| (l, m)))
        .map(|(l, m)| [l as f64 * g.dx, m as f64 * g.dy, wave.arrival[m * g.nx + l]])
        .filter(|c| c[2].is_finite())
        .collect();
    let n = cells.len() as f64;
    let mean = |k: usize| cells.iter().map(|c| c[k]).sum::<f64>() / n;
    let centre = [mean(0), mean(1), mean(2)];
    let product = |a: usize, b: usize| {
        cells
            .iter()
            .map(|c| (c[a] - centre[a]) * (c[b] - centre[b]))
            .sum::<f64>()
    };
    let (xx, yy, xy) = (product(0, 0), product(1, 1), product(0, 1));
    let (xt, yt) = (product(0, 2), product(1, 2));
    let determinant = xx * yy - xy * xy;
    // Fewer than three cells, or all in a line, make no plane. No cell at all makes this NaN.
    if cells.len() < 3 || determinant <= 1e-9 * (xx + yy).powi(2) {
        return None;
    }
    let (tx, ty) = (
        (yy * xt - xy * yt) / determinant,
        (xx * yt - xy * xt) / determinant,
    );
    (tx.hypot(ty) > 0.0).then_some((tx, ty))
}

/// The stretches of one unbroken break line where the wave is tall enough and the break slow
/// enough to ride, each running one way.
fn rides_along(
    points: &[BreakPoint],
    runs: &[Option<Run>],
    line: &[Seen],
    set: &Settings,
) -> Vec<Ride> {
    // Which way a surfer can go from here, if any.
    let way = |p: &BreakPoint| {
        let speed = p.peel_speed_ms.filter(|v| v.abs() <= set.max_speed_ms)?;
        p.height_m.filter(|&h| h >= set.min_height_m)?;
        Some(speed > 0.0)
    };
    let mut rides = Vec::new();
    let mut start = 0;
    while start < points.len() {
        let here = way(&points[start]);
        let end = (start..points.len())
            .take_while(|&n| way(&points[n]) == here)
            .last()
            .expect("the first is like itself");
        if let Some(forward) = here
            && end > start
        {
            let (length, duration) = (start + 1..=end)
                .map(|n| step(runs, line, n))
                .fold((0.0, 0.0), |sum, s| (sum.0 + s.0, sum.1 + s.1));
            let (from, to) = if forward { (start, end) } else { (end, start) };
            let place = |n: usize| (points[n].x_m, points[n].y_m);
            let heights = points[start..=end].iter().filter_map(|p| p.height_m);
            rides.push(Ride {
                from_m: place(from),
                to_m: place(to),
                length_m: length,
                duration_s: duration,
                height_m: heights.sum::<f64>() / (end - start + 1) as f64,
            });
        }
        start = end + 1;
    }
    rides
}

/// How still a pool is at a moment.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Stillness {
    pub t_s: f64,
    /// The energy left in the water, J.
    pub energy_j: f64,
    /// The fastest water where the surfers wait, m/s.
    pub speed_ms: f64,
}

/// The energy left, as a share of the wave's, and the speed, m/s, below which a pool is calm.
pub const CALM: (f64, f64) = (0.02, 0.1);

/// How long after the wave broke, at `broke` seconds, the pool is calm enough for the next one and
/// stays so, from a record in time order. `None` if it is not calm by the end of it.
pub fn reset_time(record: &[Stillness], broke: f64, wave_energy: f64) -> Option<f64> {
    let calm = |s: &Stillness| s.energy_j < CALM.0 * wave_energy && s.speed_ms < CALM.1;
    let last_rough = record.iter().rposition(|s| !calm(s));
    let first_calm = last_rough.map_or(0, |n| n + 1);
    record.get(first_calm).map(|s| (s.t_s - broke).max(0.0))
}

/// A pool run's `pool` block in `run.json`: the settings it was judged by and what came out.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Report {
    pub settings: Settings,
    #[serde(flatten)]
    pub metrics: Metrics,
    /// The water's energy in one wave, J: the machine that made it used more.
    pub energy_j: Option<f64>,
    /// From the break until the pool is calm, s ([`reset_time`]).
    pub reset_s: Option<f64>,
    pub waves_per_hour: Option<f64>,
}

impl Report {
    pub fn new(
        settings: Settings,
        metrics: Metrics,
        energy: Option<f64>,
        reset: Option<f64>,
    ) -> Self {
        Self {
            settings,
            metrics,
            energy_j: energy,
            reset_s: reset,
            waves_per_hour: reset.filter(|&s| s > 0.0).map(|s| 3600.0 / s),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const SPEED: f64 = 7.0;

    /// A made-up passage: what `(arrival, steep)` gives at each `(x, y)`, over a floor `bed`.
    struct Made {
        grid: Grid,
        bed: Vec<f32>,
        arrival: Vec<f64>,
        steep: Vec<f64>,
        crest: Vec<f64>,
    }

    impl Made {
        fn new(
            grid: Grid,
            bed: impl Fn(f64, f64) -> f64,
            times: impl Fn(f64, f64) -> (f64, f64),
        ) -> Self {
            let at: Vec<(f64, f64)> = (0..grid.ny)
                .flat_map(|j| (0..grid.nx).map(move |i| (i, j)))
                .map(|(i, j)| ((i as f64 + 0.5) * grid.dx, (j as f64 + 0.5) * grid.dy))
                .collect();
            Self {
                grid,
                bed: at.iter().map(|&(x, y)| bed(x, y) as f32).collect(),
                arrival: at.iter().map(|&(x, y)| times(x, y).0).collect(),
                steep: at.iter().map(|&(x, y)| times(x, y).1).collect(),
                crest: vec![1.0; at.len()],
            }
        }

        fn metrics(&self, set: &Settings) -> Metrics {
            metrics(
                &Passage {
                    grid: self.grid,
                    bed: &self.bed,
                    arrival: &self.arrival,
                    steep: &self.steep,
                    crest: &self.crest,
                },
                set,
            )
        }
    }

    fn after(is: bool, t: f64) -> f64 {
        if is { t } else { f64::NAN }
    }

    /// The middle one of what `of` gives along the break line.
    fn median(m: &Metrics, of: impl Fn(&BreakPoint) -> Option<f64>) -> f64 {
        let mut v: Vec<f64> = m.break_line.iter().flatten().filter_map(of).collect();
        v.sort_by(f64::total_cmp);
        v[v.len() / 2]
    }

    fn near(found: f64, expected: f64, share: f64) {
        assert!(
            (found / expected - 1.0).abs() < share,
            "{found}, not {expected}"
        );
    }

    #[test]
    fn a_straight_reef_peels_at_the_wave_s_speed_over_the_sine_of_its_angle() {
        // The wave comes straight in, and the reef is turned.
        for (angle, dx) in [(20.0, 0.5), (45.0, 0.5), (55.0, 0.5), (55.0, 0.25)] {
            let (sin, _) = f64::to_radians(angle).sin_cos();
            let tan = f64::to_radians(angle).tan();
            let grid = Grid::new((180.0 / dx) as usize, (80.0 / dx) as usize, dx, dx);
            let reef = |x: f64, y: f64| x - 40.0 - y * tan;
            let m = Made::new(
                grid,
                |x, y| (-4.0 + reef(x, y).max(0.0) / 6.0).min(-0.5),
                |x, y| (x / SPEED, after(reef(x, y) > 0.0, x / SPEED + 0.2)),
            )
            .metrics(&Settings::new(4.0, 1.2));
            assert!(m.break_line.iter().all(Option::is_some));
            let speed = median(&m, |p| p.peel_speed_ms);
            let peel = median(&m, |p| p.peel_angle_deg);
            println!("{angle} degrees, {dx} m: {speed:.3} m/s, {peel:.2} degrees");
            near(speed, SPEED / sin, 0.01);
            near(peel, angle, 0.01);
            near(median(&m, |p| p.front_speed_ms), SPEED, 1e-9);
            // Walker's relation holds at every point, not only in the middle.
            for p in m.break_line.iter().flatten() {
                let walker = SPEED / p.peel_angle_deg.unwrap().to_radians().sin();
                near(p.peel_speed_ms.unwrap(), walker, 0.10);
            }
            // The rows span 80 m less one row, and the line is longer by its slant.
            let length = m.break_line.last().unwrap().unwrap().along_m;
            near(length, (80.0 - dx) * tan.hypot(1.0), 0.01);
        }
    }

    #[test]
    fn a_wave_sent_at_an_angle_peels_along_a_reef_that_is_not_turned() {
        // The same from the other side, down -y: nothing falls between cells here.
        let (sin, cos) = f64::to_radians(50.0).sin_cos();
        let grid = Grid::new(120, 160, 0.5, 0.5);
        let arrival = |x: f64, y: f64| (x * cos - y * sin) / SPEED + 12.0;
        let m = Made::new(
            grid,
            |_, _| -1.0,
            |x, y| (arrival(x, y), after(x > 30.0, arrival(x, y) + 0.2)),
        )
        .metrics(&Settings::new(4.0, 1.2));
        for p in m.break_line.iter().flatten() {
            near(p.peel_speed_ms.unwrap(), -SPEED / sin, 1e-9);
            near(p.peel_angle_deg.unwrap(), 50.0, 1e-9);
        }
        // All of it can be ridden, from the far end to the near one.
        assert_eq!((m.rides.len(), m.riders), (1, 1));
        let ride = m.rides[0];
        assert_eq!((ride.from_m.1, ride.to_m.1), (79.75, 0.25));
        near(ride.length_m, 79.5, 1e-9);
        near(ride.duration_s, 79.5 * sin / SPEED, 1e-9);
        assert_eq!(ride.height_m, 1.0);
    }

    #[test]
    fn a_front_along_the_reef_closes_out() {
        let m = Made::new(
            Grid::new(120, 160, 0.5, 0.5),
            |_, _| -1.0,
            |x, _| (x / SPEED, after(x > 30.0, x / SPEED + 0.2)),
        )
        .metrics(&Settings::new(4.0, 1.2));
        for p in m.break_line.iter().flatten() {
            assert_eq!(p.peel_speed_ms, None);
            assert!(p.peel_angle_deg.unwrap() < 1e-6);
        }
        assert!(m.rides.is_empty());
    }

    #[test]
    fn a_ride_ends_where_the_wave_closes_out() {
        // The break runs at 8 m/s to y = 60, all of 60 to 80 m goes at once, and it runs on.
        let broke = |y: f64| 10.0 + (y.min(60.0) + (y - 80.0).max(0.0)) / 8.0;
        let m = Made::new(
            Grid::new(120, 280, 0.5, 0.5),
            |_, _| -1.0,
            |x, y| (x / SPEED, after(x > 30.0, broke(y))),
        )
        .metrics(&Settings::new(4.0, 1.2));
        assert_eq!((m.rides.len(), m.riders), (2, 2));
        let ends: Vec<(f64, f64)> = m.rides.iter().map(|r| (r.from_m.1, r.to_m.1)).collect();
        assert_eq!(ends, [(0.25, 59.75), (80.25, 139.75)]);
        for r in &m.rides {
            near(r.length_m, 59.5, 1e-9);
            near(r.duration_s, 59.5 / 8.0, 1e-9);
        }
    }

    #[test]
    fn a_peak_gives_a_left_and_a_right_and_a_low_wave_gives_neither() {
        let broke = |y: f64| 10.0 + (y - 50.0).abs() / 8.0;
        let mut made = Made::new(
            Grid::new(120, 200, 0.5, 0.5),
            |_, _| -1.0,
            |x, y| (x / SPEED, after(x > 30.0, broke(y))),
        );
        let set = Settings::new(4.0, 1.2);
        let m = made.metrics(&set);
        assert_eq!((m.rides.len(), m.riders), (2, 2));
        let mut ends: Vec<f64> = m.rides.iter().map(|r| r.to_m.1).collect();
        ends.sort_by(f64::total_cmp);
        assert_eq!(ends, [0.25, 99.75]);
        // Neither way is long enough for a surfer of its own if 60 m is asked for.
        let long = Settings {
            min_ride_m: 60.0,
            ..set
        };
        assert_eq!(made.metrics(&long).riders, 0);
        made.crest.fill(0.5);
        assert!(made.metrics(&set).rides.is_empty());
    }

    #[test]
    fn a_gap_or_a_jump_ends_the_break_line() {
        // Nothing breaks between 40 and 50 m, and past 70 m it breaks 10 m further in.
        let edge = |y: f64| if y > 70.0 { 40.0 } else { 30.0 };
        let m = Made::new(
            Grid::new(120, 200, 0.5, 0.5),
            |_, _| -1.0,
            |x, y| {
                let breaks = x > edge(y) && !(40.0..50.0).contains(&y);
                (x / SPEED, after(breaks, 10.0 + y / 8.0))
            },
        )
        .metrics(&Settings::new(4.0, 1.2));
        assert_eq!(m.break_line.iter().filter(|p| p.is_none()).count(), 20);
        let starts: Vec<f64> = m
            .break_line
            .iter()
            .flatten()
            .filter(|p| p.along_m == 0.0)
            .map(|p| p.y_m)
            .collect();
        assert_eq!(starts, [0.25, 50.25, 70.25]);
        assert_eq!(m.rides.len(), 3);
    }

    #[test]
    fn a_pool_is_reset_when_it_is_calm_and_stays_calm() {
        let at = |t_s: f64, energy_j: f64, speed_ms: f64| Stillness {
            t_s,
            energy_j,
            speed_ms,
        };
        // Quiet at 20 s, but a wave comes back; at 40 s too much still moves; calm from 50 s.
        let record = [
            at(10.0, 100.0, 3.0),
            at(20.0, 1.0, 0.05),
            at(30.0, 5.0, 0.3),
            at(40.0, 1.5, 0.2),
            at(50.0, 1.0, 0.05),
            at(60.0, 0.5, 0.02),
        ];
        assert_eq!(reset_time(&record, 8.0, 100.0), Some(42.0));
        assert_eq!(reset_time(&record[..4], 8.0, 100.0), None);
        assert_eq!(reset_time(&[], 8.0, 100.0), None);
        let report = Report::new(
            Settings::new(4.0, 1.2),
            Metrics {
                break_line: vec![],
                rides: vec![],
                riders: 0,
            },
            Some(1e6),
            Some(45.0),
        );
        assert_eq!(report.waves_per_hour, Some(80.0));
    }
}
