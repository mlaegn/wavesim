//! Where a pool's wave breaks, against the slice solver, and the numbers a pool run keeps.

use wavecore::{Bathymetry, Dispersion, G, Grid, Order, Solver, State};
use waveio::{Bed, Run, RunWriter};
use wavesim::Fronts;
use wavesim::pool::metrics::{BreakPoint, Metrics, Passage, Report, Settings, metrics};
use wavesim::pool::{STEEP, breaking};
use wavesim::slice::{Case, PoolBed};

const DEPTH: f64 = 4.0;
const HEIGHT: f64 = 1.2;

/// The depth at `x` on a line of `(x, depth)` points.
fn depth_at(profile: &[(f64, f64)], x: f64) -> f64 {
    let n = profile.partition_point(|p| p.0 < x);
    match (n.checked_sub(1).map(|m| profile[m]), profile.get(n)) {
        (Some(a), Some(b)) => a.1 + (b.1 - a.1) * (x - a.0) / (b.0 - a.0),
        (a, b) => a.or(b.copied()).expect("a profile has points").1,
    }
}

/// A solitary wave `height` tall in water `depth` deep, its crest at `start` and going along +x over
/// a floor `floor(x, y)` metres under still water, until `end` seconds.
fn one_wave(
    grid: Grid,
    floor: impl Fn(f64, f64) -> f64,
    (depth, height): (f64, f64),
    start: f64,
    end: f64,
) -> Metrics {
    let bed = Bathymetry::from_fn(&grid, |x, y| -floor(x, y));
    let solver = Solver::new(grid, bed)
        .with_order(Order::Fifth)
        .with_dispersion(Dispersion {
            breaking: breaking(),
            ..Dispersion::default()
        });
    let c = (G * (depth + height)).sqrt();
    let kappa = (3.0 * height / (4.0 * depth * depth * (depth + height))).sqrt();
    let mut s = State::zeros(&grid);
    for (i, j) in grid.interior() {
        let k = grid.idx(i, j);
        let eta = height / (kappa * (grid.centre(i, j).0 - start)).cosh().powi(2);
        (s.h[k], s.hu[k]) = (eta - solver.bed.b[k], c * eta);
    }
    let mut fronts = Fronts::new(grid, 0.5 * height, STEEP);
    fronts.record(&solver.bed, &s);
    while s.time < end {
        let dt = solver.stable_dt(&s);
        solver.step(&mut s, dt);
        fronts.record(&solver.bed, &s);
    }
    let bed: Vec<f32> = grid
        .interior()
        .map(|(i, j)| solver.bed.b[grid.idx(i, j)] as f32)
        .collect();
    metrics(
        &Passage {
            grid,
            bed: &bed,
            arrival: fronts.arrival(),
            steep: fronts.steep(),
            crest: fronts.crest(),
        },
        &Settings::new(depth, height),
    )
}

/// The slice solver's 1.2 m wave, in 4 m of water from a crest at x = 30 m, over the floor made of
/// `ramps` on cells of `dx`, until `end` seconds.
fn over(ramps: &[&str], dx: f64, end: f64) -> Metrics {
    let ramps: Vec<String> = ramps.iter().map(ToString::to_string).collect();
    let floor = PoolBed::parse(&ramps, Some(30.0)).unwrap();
    let profile = Case::Pool(floor).profile(DEPTH);
    let length = profile.last().unwrap().0;
    let grid = Grid::new((length / dx) as usize, 4, dx, dx);
    let floor = |x, _| depth_at(&profile, x);
    one_wave(grid, floor, (DEPTH, HEIGHT), 30.0, end)
}

/// A floor's ramps, and where, when and how tall the slice's wave is when its face goes vertical.
type Slice = (&'static [&'static str], (f64, f64, f64));

/// The floors of docs/pool/results.md, on which the rule was picked.
const SEEN: [Slice; 5] = [
    (&["10:0.48"], (97.92, 9.231, 1.331)),
    (&["6:0.48"], (86.65, 7.468, 1.229)),
    (&["6:0.36"], (86.03, 7.330, 1.307)),
    (&["15:1.6", "6:0.5"], (106.69, 10.505, 1.335)),
    (&["4:0.48"], (81.27, 6.638, 1.215)),
];

/// Floors the rule had not seen: what it says about them was written down before they were sliced.
const UNSEEN: [Slice; 2] = [
    (&["8:0.6"], (92.57, 8.416, 1.284)),
    (&["5:0.4"], (83.40, 6.930, 1.295)),
];

/// The break rule against the slice. Bounds set before the rule was built (docs/pool/plan.md,
/// step 4): early, by at most 3.5 m and 0.7 s.
fn breaks_like_the_slice((ramps, (slice_x, slice_t, slice_crest)): Slice, dx: f64) {
    let m = over(ramps, dx, slice_t + 0.5);
    let p: BreakPoint = m.break_line[1].expect("the wave breaks");
    let (early, sooner) = (slice_x - p.x_m, slice_t - p.t_s);
    println!(
        "{ramps:?}, {dx} m: {early:.2} m and {sooner:.2} s early, at {:.2} m in {:.2} m of \
         water, crest {:.2} m (slice {slice_crest})",
        p.x_m,
        p.depth_m,
        p.height_m.unwrap()
    );
    assert!((0.0..3.5).contains(&early), "{early} m early");
    assert!((0.0..0.7).contains(&sooner), "{sooner} s early");
    // The same wave all along the crest: it closes out.
    let mut line = m.break_line.iter().flatten();
    assert!(line.all(|p| p.peel_speed_ms.is_none()));
}

#[test]
fn a_wave_breaks_where_the_slice_says_on_the_floors_the_rule_was_picked_on() {
    for floor in SEEN {
        breaks_like_the_slice(floor, 0.5);
    }
}

#[test]
fn a_wave_breaks_where_the_slice_says_on_floors_the_rule_had_not_seen() {
    for floor in UNSEEN {
        breaks_like_the_slice(floor, 0.5);
    }
}

#[test]
#[ignore = "slow physics check: cargo test --release -- --include-ignored"]
fn a_wave_breaks_where_the_slice_says_on_finer_cells_too() {
    for floor in SEEN.into_iter().chain(UNSEEN) {
        breaks_like_the_slice(floor, 0.25);
    }
}

#[test]
fn a_pool_run_keeps_its_numbers_in_run_json() {
    let dir = std::env::temp_dir().join(format!("wavesim-pool-{}", std::process::id()));
    let m = over(&["4:0.48"], 0.5, 7.0);
    let rows = m.break_line.len();
    let x = m.break_line[0].unwrap().x_m;
    let report = Report::new(Settings::new(DEPTH, HEIGHT), m, Some(7.2e6), Some(45.0));
    let bed = Bed {
        header: Bed::header_for("pool", 2, 1, 0.5, 0.5),
        elevation: vec![-4.0; 2],
    };
    let mut w = RunWriter::create(&dir, &bed, &["eta"], serde_json::json!({})).unwrap();
    w.write_frame(0.0, &[&[0.0; 2]]).unwrap();
    w.pool(serde_json::to_value(&report).unwrap());
    w.finish().unwrap();
    let pool = Run::read(&dir).unwrap().header.pool.unwrap();
    std::fs::remove_dir_all(&dir).unwrap();
    assert_eq!(pool["break_line"].as_array().unwrap().len(), rows);
    assert_eq!(pool["break_line"][0]["x_m"], x);
    // It breaks all at once: no speed to give, and nobody rides it.
    assert!(pool["break_line"][0]["peel_speed_ms"].is_null());
    assert_eq!(pool["riders"], 0);
    assert_eq!(pool["settings"]["max_speed_ms"], 10.0);
    assert_eq!(pool["waves_per_hour"], 80.0);
    assert_eq!(pool["energy_j"], 7.2e6);
}

// ---- The peel ------------------------------------------------------------------------------

/// How a break line lies and runs, over some of its rows.
struct Peel {
    /// Between the break line and the crest as it comes in, degrees.
    angle: f64,
    /// How fast the break runs across the strip (along the crest as it comes in), m/s.
    across: f64,
}

impl Peel {
    /// Along the break line itself.
    fn along(&self) -> f64 {
        self.across / self.angle.to_radians().cos()
    }
}

/// Least-squares lines through the break points with `y` from `low` to `high`.
fn peel(m: &Metrics, low: f64, high: f64) -> Peel {
    let points: Vec<&BreakPoint> = m
        .break_line
        .iter()
        .flatten()
        .filter(|p| (low..=high).contains(&p.y_m))
        .collect();
    let n = points.len() as f64;
    let mean = |of: &dyn Fn(&BreakPoint) -> f64| points.iter().map(|p| of(p)).sum::<f64>() / n;
    let y = mean(&|p| p.y_m);
    let spread = mean(&|p| (p.y_m - y).powi(2));
    let slope = |of: &dyn Fn(&BreakPoint) -> f64| mean(&|p| (p.y_m - y) * of(p)) / spread;
    Peel {
        angle: slope(&|p| p.x_m).atan().to_degrees(),
        across: 1.0 / slope(&|p| p.t_s),
    }
}

/// A reef across a strip between two walls: from flat water `depth` deep it rises 1 in `run` to
/// `shelf` of that depth, its depth lines turned `angle` degrees from the crest. The wave is 0.3 of
/// the depth tall, as in the 3D runs, which were in 8 m of water.
#[derive(Clone, Copy)]
struct Reef {
    depth: f64,
    run: f64,
    shelf: f64,
    angle: f64,
}

/// The floor of docs/pool/results.md in 3D, 1 in 6 to 0.12 of the depth.
const POOL: Reef = Reef {
    depth: 8.0,
    run: 6.0,
    shelf: 0.12,
    angle: 20.0,
};

/// The slope of docs/3d-box.md, 1 in 15.
const V1: Reef = Reef {
    run: 15.0,
    shelf: 0.05,
    ..POOL
};

impl Reef {
    /// The solitary wave's speed in the deep water.
    fn speed(&self) -> f64 {
        (1.3 * G * self.depth).sqrt()
    }

    /// The wave over the reef, on a strip `width` wide with cells of `dx`.
    fn breaks(&self, width: f64, dx: f64) -> Metrics {
        let Self { depth, run, .. } = *self;
        let (tan, toe, shelf) = (
            self.angle.to_radians().tan(),
            15.0 * depth,
            self.shelf * depth,
        );
        let (ramp, far) = (run * (depth - shelf), width * tan);
        let length = toe + ramp + far + 3.0 * depth;
        let grid = Grid::new(
            (length / dx) as usize,
            (width / dx).round() as usize,
            dx,
            dx,
        );
        let floor = |x: f64, y: f64| (depth - (x - toe - y * tan).max(0.0) / run).max(shelf);
        let start = 0.5 * toe;
        // It slows down on the ramp; the rest is to spare.
        let end = (toe - start + far + 1.4 * ramp + 4.0 * depth) / self.speed();
        one_wave(grid, floor, (depth, 0.3 * depth), start, end)
    }

    /// On a long straight reef every place sees the same wave a little later, so the break runs
    /// along the depth lines, at the speed the crest sweeps along them.
    fn exact(&self) -> Peel {
        Peel {
            angle: self.angle,
            across: self.speed() / self.angle.to_radians().tan(),
        }
    }
}

/// Whether `found` is within `degrees` and a `share` of the speed of `expected`.
fn agree(label: &str, found: &Peel, expected: &Peel, degrees: f64, share: f64) {
    println!(
        "{label}: {:.2} degrees, {:.2} m/s across, {:.2} m/s along the line; expected {:.2}, {:.2}, \
         {:.2}",
        found.angle,
        found.across,
        found.along(),
        expected.angle,
        expected.across,
        expected.along()
    );
    let (off, ratio) = (found.angle - expected.angle, found.across / expected.across);
    assert!(off.abs() < degrees, "{label}: {off} degrees off");
    assert!((ratio - 1.0).abs() < share, "{label}: {ratio} of the speed");
}

// The bounds of these tests were set before the rule was built (docs/pool/plan.md, step 5), but
// for the first and the last, which are noted there.

/// The quick one, on a strip too narrow to get closer.
#[test]
fn a_wave_peels_along_a_turned_reef() {
    let found = peel(&POOL.breaks(32.0, 1.0), 8.0, 24.0);
    agree("32 m strip", &found, &POOL.exact(), 3.0, 0.10);
}

/// Where Basilisk's face goes vertical at z = 1, 8.06 and 15.1 m: lines through `(z, x, t)`.
fn basilisk(sections: [(f64, f64, f64); 3]) -> Peel {
    let mean = |of: fn((f64, f64, f64)) -> f64| sections.into_iter().map(of).sum::<f64>() / 3.0;
    let (z, x, t) = (mean(|s| s.0), mean(|s| s.1), mean(|s| s.2));
    let sum = |of: &dyn Fn((f64, f64, f64)) -> f64| sections.into_iter().map(of).sum::<f64>();
    let spread = sum(&|s| (s.0 - z).powi(2));
    Peel {
        angle: (sum(&|s| (s.0 - z) * (s.1 - x)) / spread)
            .atan()
            .to_degrees(),
        across: spread / sum(&|s| (s.0 - z) * (s.2 - t)),
    }
}

#[test]
#[ignore = "slow physics check: cargo test --release -- --include-ignored"]
fn a_wave_peels_on_the_strips_of_the_3d_runs_as_it_did_there() {
    // Mirror walls and all: both strips are too narrow to peel like a long reef.
    let pool = basilisk([
        (1.0, 175.96, 10.82),
        (8.06, 177.30, 11.00),
        (15.12, 178.66, 11.18),
    ]);
    let v1 = basilisk([
        (1.0, 226.2, 16.32),
        (8.06, 227.9, 16.52),
        (15.1, 230.2, 16.80),
    ]);
    for (label, reef, width, there) in [("pool floor", POOL, 16.0, pool), ("V1", V1, 32.0, v1)] {
        let found = peel(&reef.breaks(width, 0.5), 1.0, 15.12);
        agree(label, &found, &there, 2.0, 0.10);
    }
}

#[test]
#[ignore = "slow physics check: cargo test --release -- --include-ignored"]
fn a_wave_peels_along_a_long_reef_at_its_speed_over_the_sine_of_the_angle() {
    for angle in [20.0, 55.0] {
        let reef = Reef { angle, ..POOL };
        for dx in [1.0, 0.5] {
            let found = peel(&reef.breaks(64.0, dx), 16.0, 48.0);
            let label = format!("turned {angle}, {dx} m cells");
            agree(&label, &found, &reef.exact(), 1.5, 0.05);
        }
    }
}

#[test]
#[ignore = "slow physics check: cargo test --release -- --include-ignored"]
fn a_reef_turned_55_degrees_gives_a_ride_and_only_the_walls_spoil_it() {
    // At the pool's own size: a 1.2 m wave in 4 m of water, 64 m of crest.
    let reef = Reef {
        depth: DEPTH,
        angle: 55.0,
        ..POOL
    };
    let m = reef.breaks(64.0, 0.5);
    agree(
        "middle half",
        &peel(&m, 16.0, 48.0),
        &reef.exact(),
        1.5,
        0.05,
    );
    let exact = reef.exact().along();
    for p in m.break_line.iter().flatten() {
        let wall = p.y_m.min(64.0 - p.y_m);
        let ratio = p.peel_speed_ms.map_or(f64::INFINITY, |v| v / exact);
        println!(
            "{wall:.2} m from a wall, y = {:.2} m: {ratio:.3} of the speed, crest {:.2} m",
            p.y_m,
            p.height_m.unwrap()
        );
        // Two depths from a wall.
        if wall > 8.0 {
            assert!((ratio - 1.0).abs() < 0.10, "y = {}: {ratio}", p.y_m);
        }
    }
    let ride = m.rides[0];
    println!("{ride:?}");
    assert_eq!(m.riders, 1);
    assert!(ride.to_m.1 > ride.from_m.1, "it peels towards +y");
    // All of it but the last few metres by the far wall.
    let whole = 64.0 / 55f64.to_radians().cos();
    assert!((0.85..1.0).contains(&(ride.length_m / whole)), "{ride:?}");
    assert!((ride.length_m / ride.duration_s / exact - 1.0).abs() < 0.10);
}
