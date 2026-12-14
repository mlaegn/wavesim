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

/// The slice solver's 1.2 m wave, in 4 m of water from a crest at x = 30 m, over the floor made of
/// `ramps` on cells of `dx`, until `end` seconds.
fn over(ramps: &[&str], dx: f64, end: f64) -> Metrics {
    let ramps: Vec<String> = ramps.iter().map(ToString::to_string).collect();
    let floor = PoolBed::parse(&ramps, Some(30.0)).unwrap();
    let profile = Case::Pool(floor).profile(DEPTH);
    let length = profile.last().unwrap().0;
    let grid = Grid::new((length / dx) as usize, 4, dx, dx);
    let bed = Bathymetry::from_fn(&grid, |x, _| -depth_at(&profile, x));
    let solver = Solver::new(grid, bed)
        .with_order(Order::Fifth)
        .with_dispersion(Dispersion {
            breaking: breaking(),
            ..Dispersion::default()
        });
    let c = (G * (DEPTH + HEIGHT)).sqrt();
    let kappa = (3.0 * HEIGHT / (4.0 * DEPTH * DEPTH * (DEPTH + HEIGHT))).sqrt();
    let mut s = State::zeros(&grid);
    for (i, j) in grid.interior() {
        let k = grid.idx(i, j);
        let eta = HEIGHT / (kappa * (grid.centre(i, j).0 - 30.0)).cosh().powi(2);
        (s.h[k], s.hu[k]) = (eta - solver.bed.b[k], c * eta);
    }
    let mut fronts = Fronts::new(grid, 0.5 * HEIGHT, STEEP);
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
        &Settings::new(DEPTH, HEIGHT),
    )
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
