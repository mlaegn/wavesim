//! Arrival times read off a wave the solver carries, not one written down.

use wavecore::{Bathymetry, Dispersion, G, GHOST, Grid, Order, Solver, State};
use wavesim::Fronts;

#[test]
fn a_solitary_wave_arrives_at_the_speed_it_travels() {
    let (depth, a, x0) = (4.0, 0.8, 50.0);
    let c = (G * (depth + a)).sqrt();
    let kappa = (3.0 * a / (4.0 * depth * depth * (depth + a))).sqrt();
    let grid = Grid::new(400, 4, 0.5, 0.5);
    let solver = Solver::new(grid, Bathymetry::flat(&grid, depth))
        .with_order(Order::Fifth)
        .with_dispersion(Dispersion::default());
    let mut s = State::zeros(&grid);
    for (i, j) in grid.interior() {
        let k = grid.idx(i, j);
        let eta = a / (kappa * (grid.centre(i, j).0 - x0)).cosh().powi(2);
        (s.h[k], s.hu[k]) = (depth + eta, c * eta);
    }
    let mut fronts = Fronts::new(grid, a / 2.0, 0.577);
    fronts.record(&solver.bed, &s);
    while s.time < 16.0 {
        let dt = solver.stable_dt(&s);
        solver.step(&mut s, dt);
        fronts.record(&solver.bed, &s);
    }
    // Half as high as the crest, the front runs this far ahead of it.
    let ahead = 2f64.sqrt().acosh() / kappa;
    let t = |i: usize| fronts.arrival()[2 * grid.nx + i];
    for i in [180, 220, 260] {
        let expected = (grid.centre(i + GHOST, GHOST).0 - x0 - ahead) / c;
        println!("cell {i}: {:.3} s, expected {expected:.3} s", t(i));
        assert!((t(i) - expected).abs() < 0.05, "{} s, not {expected}", t(i));
    }
    let speed = 80.0 * grid.dx / (t(260) - t(180));
    println!("speed {speed:.3} m/s, theory {c:.3}");
    assert!((speed / c - 1.0).abs() < 0.01, "{speed} m/s, not {c}");
    // It does not break, so its front is never steep.
    assert!(fronts.steep().iter().all(|t| t.is_nan()));
}
