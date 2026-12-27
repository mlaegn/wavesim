//! Where a pool's wave breaks, against the slice solver, and the numbers a pool run keeps.

use wavecore::{Bathymetry, Dispersion, G, Grid, Order, Solver, State};
use waveio::{Bed, Run, RunWriter};
use wavesim::Fronts;
use wavesim::pool::metrics::{BreakPoint, Metrics, Passage, Report, Settings, metrics};
use wavesim::pool::spec::{Beach, Modules, POOL_FORMAT, Reef as PoolReef, Ride, Wave};
use wavesim::pool::{
    Cut, DESIGN_FORMAT, Design, ExportOptions, PoolBed, PoolOptions, PoolSpec, PoolSummary, STEEP,
    Section, SectionOptions, breaking, export, run_pool,
};
use wavesim::slice::{SliceOptions, Start, run_slice};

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
    let profile = floor.profile(DEPTH);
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

/// A pool run of 12 x 4 cells and three frames, made up rather than simulated, with a beach that
/// stays dry at its far end; with its `pool` block if `whole`.
fn made_up_run(dir: &std::path::Path, whole: bool) {
    let bed = Bed {
        header: Bed::header_for("made-up", 12, 4, 0.5, 0.5),
        elevation: (0..48).map(|n| -4.0 + 0.5 * (n % 12) as f32).collect(),
    };
    let waves = serde_json::json!({"near_field_end_m": 1.0});
    let mut w = RunWriter::create(dir, &bed, &["eta", "breaking"], waves).unwrap();
    for k in 0..3 {
        let eta: Vec<f32> = (bed.elevation.iter().enumerate())
            .map(|(n, b)| (0.7 * ((n + 5 * k) as f32).sin()).max(*b))
            .collect();
        let breaking: Vec<f32> = (0..48).map(|n| (n as f32 / 50.0).powi(2)).collect();
        w.write_frame(0.5 * k as f64, &[&eta, &breaking]).unwrap();
    }
    if whole {
        w.pool(serde_json::json!({"riders": 2, "break_line": [null, {"x_m": 3.0}]}));
    }
    w.finish().unwrap();
}

#[test]
fn an_export_is_the_run_on_wider_cells_to_half_a_millimetre() {
    let dir = std::env::temp_dir().join(format!("wavesim-export-{}", std::process::id()));
    let (from, to) = (dir.join("run"), dir.join("export"));
    made_up_run(&from, true);
    let opts = |coarsen, until, out: &std::path::Path| ExportOptions {
        coarsen,
        until,
        out: Some(out.into()),
    };
    let done = export(&from, &opts(2, Some(0.6), &to)).unwrap();
    assert_eq!((done.nx, done.ny, done.frames), (6, 2, 2));

    let (a, b) = (Run::read(&from).unwrap(), Run::read(&to).unwrap());
    assert_eq!(b.header.pool, a.header.pool);
    assert_eq!(b.header.waves["near_field_end_m"], 1.0);
    assert_eq!(b.header.waves["run_end_s"], 1.0);
    assert_eq!((b.header.dx, b.header.dy), (1.0, 1.0));
    assert_eq!(b.header.times, [0.0, 0.5]);
    let mean = |f: &[f32], i: usize, j: usize| {
        let at = |a: usize, b: usize| f64::from(f[(2 * j + b) * 12 + 2 * i + a]);
        (at(0, 0) + at(1, 0) + at(0, 1) + at(1, 1)) / 4.0
    };
    let fine = a.header.read_bed(&from).unwrap();
    let coarse = b.header.read_bed(&to).unwrap();
    for k in 0..2 {
        for (i, j) in (0..6).flat_map(|i| [(i, 0), (i, 1)]) {
            let n = 6 * j + i;
            let eta = f64::from(b.frame(k)[n]);
            assert!((eta - mean(a.frame(k), i, j)).abs() < 0.501e-3);
            let breaking = f64::from(b.field("breaking", k).unwrap()[n]);
            // It only grows along a row and from row to row, so a block's last cell has the most.
            let expected = a.field("breaking", k).unwrap()[(2 * j + 1) * 12 + 2 * i + 1];
            let expected = f64::from(expected);
            assert!((breaking - expected).abs() < 0.501 / 255.0);
            assert!((f64::from(coarse[n]) - mean(&fine, i, j)).abs() < 0.501e-3);
        }
        // The last column is all beach above the water, and still dry.
        assert_eq!(b.frame(k)[5], coarse[5]);
    }

    let refused = |from: &std::path::Path, o: &ExportOptions, why: &str| {
        let e = export(from, o).unwrap_err().to_string();
        assert!(e.contains(why), "{e}");
    };
    refused(&from, &opts(3, None, &to), "cannot be averaged");
    refused(&from, &opts(2, Some(-1.0), &to), "no frame");
    refused(&from, &opts(2, None, &from), "would replace the run");
    made_up_run(&from, false);
    refused(&from, &opts(2, None, &to), "not a pool run");
    std::fs::remove_dir_all(&dir).unwrap();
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

// ---- The whole command ---------------------------------------------------------------------

/// A pool with a straight reef turned `angle` degrees, 1 in 6 down the pool as in step 5.
fn strip(name: &str, angle: f64, length: f64, width: f64) -> PoolSpec {
    PoolSpec {
        format: POOL_FORMAT.into(),
        version: 1,
        name: name.into(),
        description: String::new(),
        length_m: length,
        width_m: width,
        cell_m: 0.5,
        depth_m: DEPTH,
        mirrored: false,
        wave: Wave { height_m: HEIGHT },
        modules: Modules {
            count: 4,
            delay_s: 0.0,
            taper: 0.0,
        },
        reef: PoolReef {
            point_m: (30.0, 0.0),
            angle_deg: angle,
            ramps: vec![(6.0 * angle.to_radians().cos(), 0.12 * DEPTH)],
            bulges: Vec::new(),
        },
        beach: None,
        ride: Ride::default(),
        max_duration_s: 20.0,
        frame_interval_s: 1.0,
    }
}

/// Run a pool in a directory of its own, and read back what it wrote.
fn run_in_scratch(spec: &PoolSpec) -> (PoolSummary, Run) {
    let dir = std::env::temp_dir().join(format!("wavesim-{}-{}", spec.name, std::process::id()));
    let opts = PoolOptions {
        out: dir.clone(),
        threads: 1,
        background: false,
        max_wall_seconds: None,
    };
    let summary = run_pool(spec, &opts, |_, _| {}).unwrap();
    let run = Run::read(&dir).unwrap();
    std::fs::remove_dir_all(&dir).unwrap();
    (summary, run)
}

/// Bounds set before the first run: 5% of the solitary wave's energy. Of the water pushed in, 1%: the
/// correction for the depth starts a little before the run does, and that part is not made. The peel
/// is compared row by row. Its angle, fitted over the 6 cells that 8 m of this line crosses, moves
/// by 2 degrees when the reef is moved along the pool, so the first bound, 1 degree, asked for more
/// than the strip can say.
#[test]
fn a_pool_from_a_file_breaks_like_the_reef_it_describes_and_keeps_its_water() {
    let (s, run) = run_in_scratch(&strip("closed", 20.0, 80.0, 16.0));
    // Step 5's reef, with its foot at 60 m and not 30, and a solitary wave put on the water whole.
    let same = Reef {
        depth: DEPTH,
        ..POOL
    };
    let (there, here) = (same.breaks(16.0, 0.5), &s.report.metrics);
    let rows: Vec<(BreakPoint, BreakPoint)> = there
        .break_line
        .iter()
        .zip(&here.break_line)
        .map(|(a, b)| (a.expect("it breaks"), b.expect("it breaks")))
        .collect();
    let later = rows.iter().map(|(a, b)| b.t_s - a.t_s).sum::<f64>() / rows.len() as f64;
    let worst = |of: &dyn Fn(&(BreakPoint, BreakPoint)) -> f64| {
        rows.iter().map(|r| of(r).abs()).fold(0.0, f64::max)
    };
    let x = worst(&|(a, b)| b.x_m + 30.0 - a.x_m);
    let t = worst(&|(a, b)| b.t_s - later - a.t_s);
    let h = worst(&|(a, b)| b.height_m.unwrap() / a.height_m.unwrap() - 1.0);
    println!(
        "at worst {x:.2} m, {t:.3} s and {:.1}% of the height apart",
        100.0 * h
    );
    assert!(x <= 0.5 + 1e-9, "more than a cell apart: {x} m");
    assert!(t < 0.1, "{t} s apart");
    assert!(h < 0.05, "{h} of the height apart");

    let pushed = strip("closed", 20.0, 80.0, 16.0).pushed_volume();
    println!("{:.2} m3 in, {pushed:.2} asked", s.gained_m3);
    assert!((s.gained_m3 / pushed - 1.0).abs() < 0.01);

    // The exact solitary wave's energy, docs/pool/plan.md question 3.
    let per_metre = s.report.energy_j.unwrap() / 16.0;
    println!("{:.1} kJ per metre of crest", per_metre / 1e3);
    assert!((per_metre / 190e3 - 1.0).abs() < 0.05, "{per_metre}");

    // Nothing takes the wave out of this pool.
    assert_eq!(s.report.reset_s, None);
    let pool = run.header.pool.as_ref().unwrap();
    assert_eq!(pool["energy_j"], s.report.energy_j.unwrap());
    assert_eq!(run.header.waves["pool_spec"]["name"], "closed");
    assert_eq!(run.header.times.len(), s.frames);
    let steep = run.stat("steep").unwrap();
    let p = s.report.metrics.break_line[10].unwrap();
    let n = 10 * run.header.nx + (p.x_m / 0.5) as usize;
    assert!((f64::from(steep[n]) - p.t_s).abs() < 1e-5);
}

/// To 1e-9 of the water, which is what frames in single precision can show.
#[test]
fn a_pool_with_walls_all_round_keeps_its_water_while_the_wave_runs_about_in_it() {
    let spec = PoolSpec {
        max_duration_s: 39.0,
        frame_interval_s: 13.0,
        ..strip("kept", 0.0, 80.0, 2.0)
    };
    let (_, run) = run_in_scratch(&spec);
    // The modules' push is over for good by the third frame. No cell runs dry.
    assert_eq!(run.header.times.len(), 4);
    let bed = spec.bed();
    let water = |k: usize| -> f64 {
        let deep = run.frame(k).iter().zip(&bed.elevation);
        deep.map(|(&e, &b)| f64::from(e) - f64::from(b)).sum()
    };
    let (then, later) = (water(2), water(3));
    println!("{:e} of the water gone", 1.0 - later / then);
    assert!((later / then - 1.0).abs() < 1e-9);
    assert!(water(2) > 1.05 * water(0), "the modules pushed some in");
}

#[test]
fn a_pool_with_a_beach_calms_down_and_the_run_stops() {
    let spec = PoolSpec {
        beach: Some(Beach {
            width_m: 20.0,
            strength: 1.5,
        }),
        max_duration_s: 300.0,
        ..strip("beach", 0.0, 80.0, 2.0)
    };
    let (s, _) = run_in_scratch(&spec);
    let reset = s.report.reset_s.expect("it calms down");
    let broke = s.report.metrics.break_line[0].unwrap().t_s;
    println!(
        "broke at {broke:.1} s, calm {reset:.1} s later, stopped at {:.1} s",
        s.seconds
    );
    // It is watched for ten more seconds, and no longer.
    assert!((s.seconds - (broke + reset + 10.0)).abs() < 0.5);
    assert!(
        s.gained_m3.abs() < 0.02 * spec.pushed_volume(),
        "{}",
        s.gained_m3
    );
    assert!((s.report.waves_per_hour.unwrap() * reset - 3600.0).abs() < 1e-6);
    // Square on, it closes out.
    assert!(s.report.metrics.rides.is_empty());
}

#[test]
fn a_pool_run_over_its_limit_is_refused_before_it_starts() {
    let out = std::env::temp_dir().join(format!("wavesim-pool-limit-{}", std::process::id()));
    let opts = PoolOptions {
        out: out.clone(),
        threads: 1,
        background: true,
        max_wall_seconds: Some(1.0),
    };
    let e = run_pool(&strip("limit", 20.0, 80.0, 16.0), &opts, |_, _| {}).unwrap_err();
    assert!(e.to_string().contains("more than its limit"), "{e}");
    assert!(!out.exists());
}

/// A run measured afterwards from its frames 0.05 s apart, as another model's run will be, gives
/// the break line the run measured at every step. Bounds set before the first run: the break point
/// within a cell and 0.05 s on every row, its height within 2%, the median peel within 5%.
#[test]
fn a_run_measured_from_its_frames_breaks_where_it_measured_itself() {
    let mut spec = strip("measured", 20.0, 80.0, 16.0);
    spec.frame_interval_s = 0.05;
    let (s, dir) = run_kept(&spec);
    let again = wavesim::pool::measure(&dir, &spec, wavesim::pool::STEEP).unwrap();
    assert_eq!(
        wavesim::pool::run_pool_spec(&waveio::RunHeader::read(&dir).unwrap()).as_ref(),
        Some(&spec)
    );
    let rows: Vec<(BreakPoint, BreakPoint)> = s
        .report
        .metrics
        .break_line
        .iter()
        .zip(&again.metrics.break_line)
        .map(|(a, b)| {
            (
                a.expect("it breaks"),
                b.expect("it breaks from its frames too"),
            )
        })
        .collect();
    let worst = |of: &dyn Fn(&(BreakPoint, BreakPoint)) -> f64| {
        rows.iter().map(|r| of(r).abs()).fold(0.0, f64::max)
    };
    let x = worst(&|(a, b)| b.x_m - a.x_m);
    let t = worst(&|(a, b)| b.t_s - a.t_s);
    let h = worst(&|(a, b)| b.height_m.unwrap() / a.height_m.unwrap() - 1.0);
    let median = |line: &[Option<BreakPoint>]| {
        let mut v: Vec<f64> = line
            .iter()
            .flatten()
            .filter_map(|p| p.peel_speed_ms)
            .collect();
        v.sort_by(f64::total_cmp);
        v[v.len() / 2]
    };
    let (step, frames) = (
        median(&s.report.metrics.break_line),
        median(&again.metrics.break_line),
    );
    println!(
        "at worst {x:.2} m, {t:.3} s and {:.1}% of the height apart; peel {frames:.2} m/s from the \
         frames, {step:.2} at every step",
        100.0 * h
    );
    assert!(x <= 0.5 + 1e-9, "more than a cell apart: {x} m");
    assert!(t <= 0.05, "{t} s apart");
    assert!(h < 0.02, "{h} of the height apart");
    assert!(
        (frames / step - 1.0).abs() < 0.05,
        "{frames} against {step} m/s"
    );
    // A gentler slope counts the same wave as breaking sooner, on every row, never later.
    let tan15 = 15f64.to_radians().tan();
    let sooner = wavesim::pool::measure(&dir, &spec, tan15).unwrap();
    for (at30, at15) in again
        .metrics
        .break_line
        .iter()
        .zip(&sooner.metrics.break_line)
    {
        let (at30, at15) = (at30.unwrap(), at15.expect("it breaks at 15 degrees too"));
        assert!(
            at15.t_s <= at30.t_s + 1e-9,
            "{} s at 15, {} at 30",
            at15.t_s,
            at30.t_s
        );
    }
    assert!(wavesim::pool::measure(&dir, &spec, 0.0).is_err());
    std::fs::remove_dir_all(&dir).unwrap();
}

/// And every design file there, with the pool it starts from.
#[test]
fn every_pool_file_in_the_repo_passes_the_design_checks() {
    let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/../../pools");
    let (mut pools, mut designs) = (0, 0);
    for entry in std::fs::read_dir(dir).unwrap() {
        let path = entry.unwrap().path();
        let text = std::fs::read_to_string(&path).unwrap();
        if text.contains(&format!("\"{DESIGN_FORMAT}\"")) {
            let (design, pool) = Design::read(&path).unwrap();
            design.pool_at(&pool, &design.start(&pool)).check().unwrap();
            designs += 1;
        } else {
            PoolSpec::read(&path).unwrap();
            pools += 1;
        }
    }
    assert!(pools > 0 && designs > 0);
}

/// Basin A (docs/pool/plan.md, step 7): its arm peels as a long reef does, away from the point of
/// the V and the side wall. Bound set with the plan: 10%.
#[test]
#[ignore = "slow physics check: cargo test --release -- --include-ignored"]
fn basin_a_peels_at_the_speed_it_was_designed_for() {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/../../pools/basin-a.json");
    let spec = PoolSpec::read(std::path::Path::new(path)).unwrap();
    let (s, _) = run_in_scratch(&spec);
    let exact = spec.expected_peel().unwrap();
    for p in s.report.metrics.break_line.iter().flatten() {
        let (wall, v) = (p.y_m.min(spec.width_m - p.y_m), p.peel_speed_ms);
        println!(
            "y = {:.2} m: breaks at x = {:.1} m in {:.2} m, {:.2} m high, peels at {:.2} m/s",
            p.y_m,
            p.x_m,
            p.depth_m,
            p.height_m.unwrap_or(f64::NAN),
            v.unwrap_or(f64::NAN)
        );
        if wall > 10.0 {
            let ratio = v.expect("a speed") / exact;
            assert!((ratio - 1.0).abs() < 0.10, "y = {}: {ratio}", p.y_m);
        }
    }
    println!("{:?}", s.report.metrics.rides);
    println!(
        "energy {:?} J, reset {:?} s",
        s.report.energy_j, s.report.reset_s
    );
    assert_eq!(s.report.metrics.riders, 1);
}

// ---- A section along the wave's path, for the slice solver ----------------------------------

/// A strip with its reef's foot `foot` metres from the modules and room on the shelf beyond for
/// a section's slice: 1 in 6 down the pool to 0.48 m, turned `angle` degrees.
fn sectioned(name: &str, angle: f64, foot: f64, width: f64) -> PoolSpec {
    let length = (foot + width * angle.to_radians().tan() + 70.0).ceil();
    let mut spec = strip(name, angle, length, width);
    spec.reef.point_m = (foot, 0.0);
    spec.max_duration_s = 18.0;
    spec
}

/// Run a pool into a directory of its own and keep it, for sections to be cut from.
fn run_kept(spec: &PoolSpec) -> (PoolSummary, std::path::PathBuf) {
    let dir = std::env::temp_dir().join(format!("wavesim-{}-{}", spec.name, std::process::id()));
    let opts = PoolOptions {
        out: dir.clone(),
        threads: 1,
        background: false,
        max_wall_seconds: None,
    };
    (run_pool(spec, &opts, |_, _| {}).unwrap(), dir)
}

const SECTION: SectionOptions = SectionOptions {
    threads: 1,
    background: false,
    max_wall_seconds: None,
};

/// The depth at `x` on the slice's floor.
fn floor_at(start: &Start, x: f64) -> f64 {
    depth_at(&start.profile, x)
}

/// Square on to a straight reef the path is the row itself, and the section is the made-up floor
/// of docs/pool/results.md under the pool's own wave. Bounds set before the first run: the path
/// within 0.1 degrees of the row; the hand-off within a step of where it is meant to be; the floor
/// within the centimetre it is simplified to.
///
/// A fourth bound, the wave within 5% of its height of a solitary wave as tall, was wrong and is
/// gone: handed over at the foot, as first written, the wave's front is already on the ramp, 9 cm
/// above a solitary wave's, and the modules leave a dip 9 cm deep behind it, which a solitary wave
/// does not have. Whether that matters is what the slow test below finds out. What it is now: the
/// wave on the flat floor within 5% of the height asked for, and the water under its crest as fast
/// as a solitary wave's as tall, within 5%, which a velocity sampled the wrong way along the path
/// would not be. That bound found the bump at the foot ([`wavesim::pool::BEFORE_FOOT`]): handed
/// over there, the water under the crest was 1.15 m/s against a solitary wave's 2.01.
#[test]
fn a_section_square_on_to_a_straight_reef_is_its_floor_under_the_pool_s_wave() {
    let spec = sectioned("section-square", 0.0, 55.0, 2.0);
    let (_, dir) = run_kept(&spec);
    let section = Section {
        y: 1.0,
        handoff_depth: None,
    };
    let (start, cut) = wavesim::pool::section(&dir, section, 0.2, &SECTION).unwrap();
    println!("{cut:?}");
    assert!(cut.heading_deg.abs() < 0.1 && cut.heading_start_deg.abs() < 0.1);
    // Two depths short of the foot, at 55 m, to within a step.
    assert!(
        (46.75..=47.0).contains(&cut.handoff_xy.0),
        "{:?}",
        cut.handoff_xy
    );
    assert!((cut.foot_at - cut.handoff_at - 2.0 * DEPTH).abs() < 1e-9);
    assert!((cut.handoff_depth - DEPTH).abs() < 1e-6);
    assert!((cut.crest / cut.run_crest - 1.0).abs() < 0.03);
    // The wave the modules made is as tall as asked on the flat floor, 5 to 35 m short of the
    // foot. At the foot itself it is taller, 1.27 m: the steep ramp ahead sends some back.
    let run = Run::read(&dir).unwrap();
    let (crests, nx) = (run.stat("crest").unwrap(), run.header.nx);
    for x in [20.0, 35.0, 50.0] {
        let c = f64::from(crests[2 * nx + (x / 0.5) as usize]);
        assert!((c / HEIGHT - 1.0).abs() < 0.05, "{c} m at {x} m");
    }
    // The section's floor is the made-up one, its foot at 60 m, from 7.5 depths behind the
    // hand-off, and on six depths past the break point, which is on the shelf: further than the
    // made-up floor's six depths past the top of the ramp.
    let made_up = PoolBed::parse(&["6:0.48".to_string()], None)
        .unwrap()
        .profile(DEPTH);
    let to_made_up = |s: f64| s - cut.handoff_at + cut.handoff_xy.0 + 5.0;
    let (first, end) = (start.profile[0].0, start.profile.last().unwrap().0);
    assert!((cut.handoff_at - first - 7.5 * DEPTH).abs() <= 0.25);
    assert!((end - cut.break_at - 6.0 * DEPTH).abs() <= 0.5);
    let last = end.min(made_up.last().unwrap().0 + cut.handoff_at - cut.handoff_xy.0 - 5.0);
    for k in 0..=200 {
        let s = first + (last - first) * k as f64 / 200.0;
        let (here, there) = (floor_at(&start, s), depth_at(&made_up, to_made_up(s)));
        assert!(
            (here - there).abs() <= 0.011,
            "{here} m deep at {s} m, made-up {there} m"
        );
    }
    // The water under the crest, against a solitary wave as tall on flat water.
    let top = |tank: &waveslice::Tank| {
        let k = (0..tank.surface.len())
            .max_by(|&a, &b| tank.surface[a].1.total_cmp(&tank.surface[b].1))
            .unwrap();
        (tank.surface[k].1, tank.velocity()[k].0)
    };
    let (crest, speed) = top(&start.tank);
    let solitary = waveslice::Solitary {
        g: G,
        depth: DEPTH,
        height: crest,
        crest: 50.0,
    };
    let flat = waveslice::Tank::over(&solitary, &[(0.0, DEPTH), (100.0, DEPTH)], 0.2);
    let (_, alone) = top(&flat);
    println!("crest {crest:.3} m, the water under it at {speed:.3} m/s; alone {alone:.3} m/s");
    assert!((speed / alone - 1.0).abs() < 0.05);
    assert_eq!(start.settings["case"], "pool");
    // Running the pool again to the hand-off has a time limit too.
    let mut quick = SECTION;
    quick.max_wall_seconds = Some(1e-6);
    let e = wavesim::pool::section(&dir, section, 0.2, &quick)
        .map(|_| ())
        .unwrap_err()
        .to_string();
    assert!(e.contains("more than its limit"), "{e}");
    std::fs::remove_dir_all(&dir).unwrap();
}

/// The section of a reef turned 20 degrees, on a strip `width` wide, through the middle row.
fn turned_section(name: &str, width: f64) -> (Cut, f64, std::path::PathBuf) {
    let mut spec = sectioned(name, 20.0, 55.0, width);
    // Long enough for the middle row to break.
    spec.max_duration_s = 18.0 + (width - 16.0) / 4.0;
    let (_, dir) = run_kept(&spec);
    let section = Section {
        y: 0.5 * width,
        handoff_depth: None,
    };
    let (start, cut) = wavesim::pool::section(&dir, section, 0.2, &SECTION).unwrap();
    // Snell's law, with the front's speed from the arrival times over a metre on the side it came
    // from: past the break point, on the shelf, the broken wave never rises to the arrival mark.
    let run = Run::read(&dir).unwrap();
    let (arrival, nx) = (run.stat("arrival").unwrap(), run.header.nx);
    let speed = |x: f64, y: f64| {
        let (i, j) = ((x / 0.5) as usize, (y / 0.5) as usize);
        let t = |i: usize, j: usize| f64::from(arrival[j * nx + i]);
        let (tx, ty) = (
            t(i, j) - t(i - 2, j),
            (t(i - 1, j + 2) - t(i - 1, j - 2)) / 2.0,
        );
        assert!(
            tx.is_finite() && ty.is_finite(),
            "no arrival time near ({x}, {y})"
        );
        1.0 / tx.hypot(ty)
    };
    let first = &start.settings["section"]["path"][0];
    let p = cut.break_point;
    let (deep, here) = (
        speed(first[0].as_f64().unwrap(), first[1].as_f64().unwrap()),
        speed(p.x_m, p.y_m),
    );
    let snell = (here / deep * 20f64.to_radians().sin()).asin().to_degrees() - 20.0;
    println!(
        "{width} m wide: heading {:.2} deg at the break, {:.2} where the slice begins; Snell \
         {snell:.2} (front {here:.2} m/s there, {deep:.2} deep)",
        cut.heading_deg, cut.heading_start_deg
    );
    (cut, snell, dir)
}

/// On a reef turned 20 degrees the path runs straight down the pool to the foot, then turns
/// towards the depth lines' normal, which points 20 degrees towards -y. Bound set before the first
/// run: 0.5 degrees where the slice begins, 30 m back. (Right at the foot it is 4 degrees off over
/// a few metres, where water the ramp sends back raises the surface before the front arrives.)
#[test]
fn a_section_of_a_turned_reef_follows_the_wave_as_it_turns() {
    let (cut, _, dir) = turned_section("section-turned", 16.0);
    assert!(cut.heading_start_deg.abs() < 0.5);
    assert!(cut.heading_deg < -1.0, "it turned");
    std::fs::remove_dir_all(&dir).unwrap();
}

/// And as far as it turns, Snell's law: along a long straight reef every place sees the same wave
/// a little later, so the sine of the angle between the path and the depth lines' normal goes as
/// the front's speed. Bound set before the first run: 2 degrees at the break.
///
/// Only on a wide strip. On one 16 m wide the path turned to -4.2 degrees, the law said -6.4: its
/// walls are mirrors, so its reef is a zigzag with points 32 m apart, and the middle of the strip
/// feels them. On 48 m: -6.30 and -6.60.
#[test]
#[ignore = "slow physics check: cargo test --release -- --include-ignored"]
fn a_section_of_a_long_turned_reef_turns_as_snell_s_law_says() {
    let (cut, snell, dir) = turned_section("section-snell", 48.0);
    assert!(cut.heading_start_deg.abs() < 0.5);
    assert!((cut.heading_deg - snell).abs() < 2.0);
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_section_that_cannot_be_cut_is_refused_with_the_reason() {
    // The foot 30 m from the modules leaves too little water behind the crest for a slice.
    let (_, dir) = run_kept(&sectioned("section-refused", 0.0, 30.0, 2.0));
    let refused = |dir: &std::path::Path, y: f64, depth: Option<f64>, why: &str| {
        let section = Section {
            y,
            handoff_depth: depth,
        };
        let e = wavesim::pool::section(dir, section, 0.2, &SECTION)
            .map(|_| ())
            .unwrap_err()
            .to_string();
        assert!(e.contains(why), "expected \"{why}\" in: {e}");
    };
    refused(&dir, 5.0, None, "2 m across");
    refused(&dir, 1.0, Some(0.3), "deeper than the break point's");
    refused(&dir, 1.0, Some(4.5), "no deeper than the pool's");
    refused(&dir, 1.0, None, "reaches only");
    std::fs::remove_dir_all(&dir).unwrap();
    // A run that is not a pool's.
    let other = std::env::temp_dir().join(format!("wavesim-section-other-{}", std::process::id()));
    made_up_run(&other, false);
    refused(&other, 1.0, None, "not a pool run");
    std::fs::remove_dir_all(&other).unwrap();
}

/// The slice of the square-on section breaks as the slice of the same floor from a solitary wave
/// put on the water whole (docs/pool/results.md, `out/pool/r6-0.48`), within the bounds the
/// hand-off from the main model was held to on the steep beach (docs/usage.md): the face vertical
/// within 2 m and 0.2 s, the crest then within 5%, the lip's throw within 15%, the tube within 20%.
/// Distances from the reef's foot, times from when the crest passed the hand-off point.
#[test]
#[ignore = "slow physics check: cargo test --release -- --include-ignored"]
fn a_section_breaks_as_the_slice_of_its_floor_does() {
    // That slice: the crest from 30 m to the foot at 60 m at the solitary wave's speed.
    let speed = waveslice::Solitary {
        g: G,
        depth: DEPTH,
        height: HEIGHT,
        crest: 30.0,
    }
    .speed();
    let (vertical_x, vertical_time) = (86.67011040311242 - 60.0, 7.471476823569105);
    let (crest, throw, tube) = (1.2279388757026235, 4.208233272751457, 0.4105371921141851);

    let spec = sectioned("section-slice", 0.0, 55.0, 2.0);
    let (_, dir) = run_kept(&spec);
    let section = Section {
        y: 1.0,
        handoff_depth: None,
    };
    let (start, cut) = wavesim::pool::section(&dir, section, 0.2, &SECTION).unwrap();
    let out = dir.join("slice");
    let opts = SliceOptions {
        finest: 0.2,
        frame_every: 50,
        out,
        max_wall_seconds: None,
    };
    let s = run_slice(start, &opts).unwrap();
    let (c, l) = (s.curl.expect("it curls"), s.landing.expect("its lip lands"));
    // That slice's crest reached where this one was handed over this long before its face stood.
    let from_handoff = 60.0 - (cut.foot_at - cut.handoff_at) - 30.0;
    let vertical_t = vertical_time - from_handoff / speed;
    let (x, t) = (c.x - cut.foot_at, c.time - cut.time);
    println!(
        "face vertical {x:.2} m past the foot and {t:.3} s after the hand-off (made-up: \
         {vertical_x:.2} m, {vertical_t:.3} s), crest {:.3} m ({crest:.3}), throw {:.2} m ({throw:.2}), tube {:.3} m2 \
         ({tube:.3}), in {:.0} s",
        c.crest, l.throw, l.tube_area, s.seconds
    );
    assert_eq!(s.ended, "landed");
    assert!((x - vertical_x).abs() < 2.0);
    assert!((t - vertical_t).abs() < 0.2);
    assert!((c.crest / crest - 1.0).abs() < 0.05);
    assert!((l.throw / throw - 1.0).abs() < 0.15);
    assert!((l.tube_area / tube - 1.0).abs() < 0.20);
    std::fs::remove_dir_all(&dir).unwrap();
}
