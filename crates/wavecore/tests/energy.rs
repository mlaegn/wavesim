//! The energy measure against waves whose energy is known.

use std::f64::consts::TAU;

use wavecore::{
    Bathymetry, Dispersion, FRESH_WATER, FluxHistory, FluxSource, G, Grid, Order, Solver, State,
    linear_wave,
};

const DEPTH: f64 = 4.0;

fn flat(grid: Grid, dispersive: bool) -> Solver {
    let solver = Solver::new(grid, Bathymetry::flat(&grid, DEPTH)).with_order(Order::Fifth);
    if dispersive {
        solver.with_dispersion(Dispersion::default())
    } else {
        solver
    }
}

/// The exact SGN solitary wave of height `a`: its speed, and how fast it falls off.
fn solitary(a: f64) -> (f64, f64) {
    (
        (G * (DEPTH + a)).sqrt(),
        (3.0 * a / (4.0 * DEPTH * DEPTH * (DEPTH + a))).sqrt(),
    )
}

/// Its energy per metre of crest, from its exact profile: `u = c eta / h`, and `u`'s slope.
fn solitary_energy(a: f64) -> f64 {
    let (c, kappa) = solitary(a);
    let (n, reach) = (40_000, 15.0 / kappa);
    let dx = 2.0 * reach / f64::from(n);
    (0..n)
        .map(|i| {
            let x = -reach + (f64::from(i) + 0.5) * dx;
            let eta = a / (kappa * x).cosh().powi(2);
            let slope = -2.0 * kappa * (kappa * x).tanh() * eta;
            let h = DEPTH + eta;
            let (u, du) = (c * eta / h, c * DEPTH * slope / (h * h));
            let density = 0.5 * h * u * u + h.powi(3) * du * du / 6.0 + 0.5 * G * eta * eta;
            FRESH_WATER * density * dx
        })
        .sum()
}

fn solitary_state(grid: &Grid, a: f64, x0: f64) -> State {
    let (c, kappa) = solitary(a);
    let mut s = State::zeros(grid);
    for (i, j) in grid.interior() {
        let k = grid.idx(i, j);
        let eta = a / (kappa * (grid.centre(i, j).0 - x0)).cosh().powi(2);
        (s.h[k], s.hu[k]) = (DEPTH + eta, c * eta);
    }
    s
}

#[test]
fn a_solitary_wave_has_the_energy_of_its_exact_profile() {
    let grid = Grid::new(600, 4, 0.5, 0.5);
    let width = grid.ny as f64 * grid.dy;
    for ratio in [0.1, 0.2, 0.3] {
        let a = ratio * DEPTH;
        let exact = solitary_energy(a);
        let measured = flat(grid, true).energy(&mut solitary_state(&grid, a, 150.0), 0.0);
        let munk = 8.0 / (3.0 * 3f64.sqrt()) * FRESH_WATER * G * (a * DEPTH).powf(1.5);
        println!(
            "a/h {ratio}: {:.1} kJ/m, exact {:.1}, Munk {:.1}; {:.1}% of it vertical",
            measured.total() / width / 1e3,
            exact / 1e3,
            munk / 1e3,
            100.0 * measured.vertical / measured.total()
        );
        let off = measured.total() / width / exact - 1.0;
        assert!(off.abs() < 0.005, "a/h {ratio}: {off}");
        // Shallow water counts the same flow without its rise and fall.
        let shallow = flat(grid, false).energy(&mut solitary_state(&grid, a, 150.0), 0.0);
        assert_eq!(shallow.vertical, 0.0);
        assert_eq!(shallow.potential, measured.potential);
        assert_eq!(shallow.horizontal, measured.horizontal);
    }
}

#[test]
fn a_linear_wave_has_an_eighth_of_rho_g_h_squared_per_square_metre() {
    // Two wavelengths running along `y`, where the domain wraps around and has no walls.
    let grid = Grid::new(8, 160, 0.5, 0.5);
    let length = grid.ny as f64 * grid.dy / 2.0;
    let k = TAU / length;
    let omega = k * (G * DEPTH / (1.0 + (k * DEPTH).powi(2) / 3.0)).sqrt();
    let c = linear_wave(omega, DEPTH, true).phase_speed;
    let height = 0.01;
    let mut s = State::zeros(&grid);
    for (i, j) in grid.interior() {
        let m = grid.idx(i, j);
        let eta = 0.5 * height * (k * grid.centre(i, j).1).sin();
        (s.h[m], s.hv[m]) = (DEPTH + eta, c * eta);
    }
    let e = flat(grid, true).with_periodic_y().energy(&mut s, 0.0);
    let area = (grid.nx * grid.ny) as f64 * grid.dx * grid.dy;
    let expected = FRESH_WATER * G * height * height / 8.0;
    println!("{e:?}, {} of {expected} J/m^2", e.total() / area);
    assert!((e.total() / area / expected - 1.0).abs() < 0.005);
    // Half of it is the surface's, half the flow's.
    assert!((2.0 * e.potential / e.total() - 1.0).abs() < 0.005);
}

#[test]
fn still_water_has_no_energy_whatever_the_bed_or_the_level() {
    // A beach from 3 m deep to 2 m above, still at three levels; each counted from its own.
    let grid = Grid::new(50, 4, 1.0, 1.0);
    let bed = Bathymetry::from_fn(&grid, |x, _| -3.0 + 0.1 * x);
    let solver = Solver::new(grid, bed.clone());
    for level in [-0.5, 0.0, 0.7] {
        let mut s = State::lake_at_rest(&grid, &bed, level);
        let e = solver.energy(&mut s, level).total();
        assert!(e.abs() < 1e-6, "level {level}: {e} J");
    }
    // 1 m^2 of land 1 m above still water with 0.5 m of water on it: 500 kg lifted 1.25 m.
    let mut s = State::lake_at_rest(&grid, &bed, 0.0);
    let k = grid.idx(wavecore::GHOST + 39, wavecore::GHOST);
    let ground = bed.b[k];
    s.h[k] = 0.5;
    let e = solver.energy(&mut s, 0.0).total();
    let lifted = 500.0 * G * (ground + 0.25);
    assert!((e / lifted - 1.0).abs() < 1e-9, "{e} J, not {lifted}");
}

#[test]
#[ignore = "slow physics check: cargo test --release -- --include-ignored"]
fn a_wave_that_does_not_break_keeps_its_energy() {
    let grid = Grid::new(600, 4, 0.5, 0.5);
    let solver = flat(grid, true);
    let mut s = solitary_state(&grid, 0.2 * DEPTH, 60.0);
    let before = solver.energy(&mut s, 0.0).total();
    while s.time < 20.0 {
        let dt = solver.stable_dt(&s).min(20.0 - s.time + 1e-9);
        solver.step(&mut s, dt);
    }
    let kept = solver.energy(&mut s, 0.0).total() / before;
    println!("after 20 s: {:.2}% of its energy", 100.0 * kept);
    assert!((kept - 1.0).abs() < 0.005, "{kept}");
}

#[test]
#[ignore = "slow physics check: cargo test --release -- --include-ignored"]
fn a_wave_maker_puts_in_the_energy_of_the_wave_it_is_asked_for() {
    // What a pool's energy per wave will be: pushed in at the wall, counted once the push is over.
    let a = 0.2 * DEPTH;
    let (c, kappa) = solitary(a);
    let middle = 7.6 / (kappa * c);
    let push = FluxHistory::from_fn(0.02, 2.0 * middle, |t| {
        c * a / (kappa * c * (t - middle)).cosh().powi(2)
    });
    let grid = Grid::new(400, 4, 0.5, 0.5);
    let solver = flat(grid, true).with_flux_source(FluxSource::at_wall(0.0, push));
    let mut s = State::lake_at_rest(&grid, &solver.bed, 0.0);
    while s.time < middle + 80.0 / c {
        let dt = solver.stable_dt(&s);
        solver.step(&mut s, dt);
    }
    let put_in = solver.energy(&mut s, 0.0).total() / (grid.ny as f64 * grid.dy);
    let ratio = put_in / solitary_energy(a);
    println!("{:.1} kJ/m, {ratio:.4} of the wave's", put_in / 1e3);
    assert!((ratio - 1.0).abs() < 0.03, "{ratio}");
}
