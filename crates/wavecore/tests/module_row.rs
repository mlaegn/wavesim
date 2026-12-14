//! A row of wave-maker modules (`wavecore::FluxSource::row`) against linear theory: fired together
//! it is one paddle, fired in turn it sends its wave off at an angle, and modules too wide for the
//! wave send spurious ones as well.

mod common;

use std::f64::consts::{PI, TAU};

use common::{Harmonic, col, run_and_analyse};
use wavecore::{
    Bathymetry, Dispersion, FluxHistory, FluxSource, G, GHOST, Grid, Order, Solver, Sponge, Stand,
    State, linear_wave,
};

const DEPTH: f64 = 3.0;

fn sgn(grid: Grid, depth: f64) -> Solver {
    Solver::new(grid, Bathymetry::flat(&grid, depth))
        .with_order(Order::Fifth)
        .with_dispersion(Dispersion::default())
}

/// Largest difference between two states' depths.
fn apart(grid: &Grid, a: &State, b: &State) -> f64 {
    grid.interior().fold(0.0, |m: f64, (i, j)| {
        let k = grid.idx(i, j);
        m.max((a.h[k] - b.h[k]).abs())
    })
}

/// A steady flux of amplitude `q` that grows over two periods, runs for `periods` in all, and
/// dies down over the last two.
fn steady(q: f64, omega: f64, periods: f64) -> FluxHistory {
    let (period, duration) = (TAU / omega, periods * TAU / omega);
    FluxHistory::from_fn(period / 400.0, duration, |t| {
        let edge = (t.min(duration - t) / (2.0 * period)).min(1.0);
        0.5 * (1.0 - (PI * edge).cos()) * q * (omega * t).sin()
    })
}

#[test]
fn a_row_fired_together_is_one_source() {
    // In shallow water, where nothing is solved to a tolerance. A module pushing alone must do
    // something else, or the test says nothing.
    let grid = Grid::new(40, 40, 1.0, 1.0);
    let one = FluxSource::at_wall(
        0.0,
        FluxHistory::from_fn(0.05, 20.0, |t| (PI * t / 20.0).sin().powi(2)),
    );
    for periodic in [false, true] {
        let run = |sources: Vec<FluxSource>| {
            let mut solver = Solver::new(grid, Bathymetry::flat(&grid, 4.0));
            if periodic {
                solver = solver.with_periodic_y();
            }
            let solver = solver.with_flux_sources(sources);
            let mut s = State::lake_at_rest(&grid, &solver.bed, 0.0);
            for _ in 0..500 {
                solver.step(&mut s, 0.025);
            }
            s
        };
        let row = one.row(0.0, 40.0, 8, 0.0);
        let whole = run(vec![one.clone()]);
        let off = apart(&grid, &whole, &run(row.clone()));
        let alone = apart(&grid, &whole, &run(vec![row[2].clone()]));
        println!("periodic {periodic}: {off:.1e} apart; one module alone {alone:.2}");
        assert!(off < 1e-12, "periodic {periodic}: {off}");
        assert!(alone > 0.05, "periodic {periodic}: {alone}");
    }
}

/// A wave among those that leave a row: its wavenumber along the row and away from it, rad/m, and
/// its amplitude.
#[derive(Clone, Copy, Debug)]
struct Wave {
    ky: f64,
    kx: f64,
    amplitude: f64,
}

impl Wave {
    fn angle(&self) -> f64 {
        self.ky.atan2(self.kx).to_degrees()
    }
}

/// The waves leaving a row of `count` modules in the wall of a domain `width` m wide and periodic
/// alongshore, whose steady pushes of amplitude `q` are timed so that `turns` waves fit along it.
/// Found on flat water with `cells` cells to a wavelength, two wavelengths out, by how the surface varies in time and along `y`.
fn waves_from_a_row(
    omega: f64,
    q: f64,
    (width, ny): (f64, usize),
    count: usize,
    turns: i32,
    cells: usize,
) -> Vec<Wave> {
    let k = linear_wave(omega, DEPTH, true).k;
    let (length, period) = (TAU / k, TAU / omega);
    let dx = length / cells as f64;
    let grid = Grid::new(19 * cells / 5, ny, dx, width / ny as f64);
    // All along the row the push comes `turns` periods later.
    let delay = f64::from(turns) * period / count as f64;
    let source = FluxSource::at_wall(0.0, steady(q, omega, 16.0));
    let solver = sgn(grid, DEPTH)
        .with_periodic_y()
        .with_flux_sources(source.row(0.0, width, count, delay))
        .with_sponge(Sponge::new(4 * cells / 3, 8.0 / period).edges(false, true, false, false));
    let mut s = State::lake_at_rest(&grid, &solver.bed, 0.0);

    // Two columns about an eighth of a wavelength apart.
    let (near, apart) = (col(&grid, 1.9 * length), cells / 8);
    let probes: Vec<(usize, usize)> = [near, near + apart]
        .iter()
        .flat_map(|&i| (0..ny).map(move |j| (i, GHOST + j)))
        .collect();
    let late = f64::from(turns.abs()) + 6.0;
    let window = (late * period, (late + 4.0) * period);
    let mut seen = Harmonic::new(omega, window, probes.len());
    while s.time < window.1 {
        let dt = solver.stable_dt(&s).min(window.1 - s.time + 1e-9);
        solver.step(&mut s, dt);
        let eta: Vec<f64> = probes
            .iter()
            .map(|&(i, j)| s.h[grid.idx(i, j)] + solver.bed.b[grid.idx(i, j)])
            .collect();
        seen.record(s.time, dt, &eta);
    }
    let seen = seen.result();

    // Along `y` the surface is a sum of `exp(-i ky y)` with whole numbers of waves in the width.
    let part = |column: &[(f64, f64)], m: i32| {
        let (mut re, mut im) = (0.0, 0.0);
        for (j, (amplitude, phase)) in column.iter().enumerate() {
            let turn = TAU * f64::from(m) * (j as f64 + 0.5) / ny as f64;
            re += amplitude * (phase + turn).cos() / ny as f64;
            im += amplitude * (phase + turn).sin() / ny as f64;
        }
        (re.hypot(im), im.atan2(re))
    };
    let most = (k * width / TAU) as i32;
    (-most..=most)
        .map(|m| {
            let (a, b) = (part(&seen[..ny], m), part(&seen[ny..], m));
            let lag = (a.1 - b.1).rem_euclid(TAU);
            Wave {
                ky: TAU * f64::from(m) / width,
                kx: lag / (apart as f64 * dx),
                amplitude: 0.5 * (a.0 + b.0),
            }
        })
        .collect()
}

/// What linear theory gives a wave with this `ky` from modules `b` wide pushing `q`.
fn expected(omega: f64, q: f64, b: f64, ky: f64) -> (f64, f64) {
    let wave = linear_wave(omega, DEPTH, true);
    let angle = (ky / wave.k).asin();
    let half = 0.5 * ky * b;
    let steps = if half == 0.0 { 1.0 } else { half.sin() / half };
    (
        angle.to_degrees(),
        q / (wave.phase_speed * angle.cos()) * steps.abs(),
    )
}

/// The angular frequency of a wave `length` metres long.
fn omega_of(length: f64) -> f64 {
    let k = TAU / length;
    k * (G * DEPTH / (1.0 + (k * DEPTH).powi(2) / 3.0)).sqrt()
}

#[test]
fn a_row_fired_in_turn_sends_its_wave_off_at_an_angle() {
    // Twenty modules of 5 m and a wave 50 m long, one period's delay along the whole row:
    // sin(theta) = c delay / b = 50 / 100.
    let (omega, q, width) = (omega_of(50.0), 0.05, 100.0);
    let waves = waves_from_a_row(omega, q, (width, 40), 20, 1, 30);
    let (angle, amplitude) = expected(omega, q, 5.0, TAU / width);
    assert!((angle - 30.0).abs() < 1e-9);
    let energy = |w: &Wave| w.amplitude.powi(2) * w.kx;
    for w in &waves {
        println!(
            "ky {:+.4}: {:.4} m at {:.2} deg",
            w.ky,
            w.amplitude,
            w.angle()
        );
    }
    let main = waves.iter().find(|w| w.ky > 0.0 && w.ky < 0.07).unwrap();
    println!("theory {amplitude:.4} m at {angle:.2} deg");
    assert!((main.angle() - angle).abs() < 0.5, "{main:?}");
    assert!((main.amplitude / amplitude - 1.0).abs() < 0.01, "{main:?}");
    let stray: f64 = waves.iter().map(energy).sum::<f64>() - energy(main);
    println!("in other waves: {:.1e} of the energy", stray / energy(main));
    assert!(stray < 0.01 * energy(main), "{stray}");
}

#[test]
#[ignore = "slow physics check: cargo test --release -- --include-ignored"]
fn modules_too_wide_for_the_wave_send_a_second_one() {
    // A wave 40 m long sent at 30 degrees needs modules narrower than 40 / 1.5 = 26.7 m. Modules
    // of 8, 20 and 32 m, in a domain 160 m wide that two waves fit along.
    let (omega, q, width) = (omega_of(40.0), 0.05, 160.0);
    let k = TAU / 40.0;
    for count in [20, 8, 5] {
        let b = width / count as f64;
        let waves = waves_from_a_row(omega, q, (width, 80), count, 2, 45);
        let main_ky = 2.0 * TAU / width;
        let energy = |w: &Wave| w.amplitude.powi(2) * w.kx;
        let mut left = waves.iter().map(energy).sum::<f64>();
        let mut main = 0.0;
        for n in -3..=3 {
            let ky = main_ky + TAU * f64::from(n) / b;
            if ky.abs() >= k {
                continue;
            }
            let w = waves.iter().find(|w| (w.ky - ky).abs() < 1e-9).unwrap();
            let (angle, amplitude) = expected(omega, q, b, ky);
            println!(
                "{b} m modules, n = {n}: {:.4} m at {:.1} deg, theory {amplitude:.4} m at {angle:.1}",
                w.amplitude,
                w.angle()
            );
            assert!((w.angle() - angle).abs() < 2.0, "{b} m, n = {n}: {w:?}");
            assert!(
                (w.amplitude / amplitude - 1.0).abs() < 0.03,
                "{b} m, n = {n}: {w:?}"
            );
            assert!(n == 0 || b > 40.0 / 1.5, "{b} m modules are narrow enough");
            left -= energy(w);
            if n == 0 {
                main = energy(w);
            }
        }
        println!("{b} m modules: {:.1e} of the energy elsewhere", left / main);
        assert!(
            left < 0.01 * main,
            "{b} m modules: {left} of {main} elsewhere"
        );
    }
}

#[test]
#[ignore = "slow physics check: cargo test --release -- --include-ignored"]
fn a_wave_from_a_row_turns_on_a_beach_as_snell_says() {
    // The beach, the wave and the bounds of the swell maker's test in waves.rs, with a row of
    // twenty modules of 5 m in open water in its place.
    let (dx, dy) = (0.5, 2.5);
    let (nx, ny) = (900, 40);
    let grid = Grid::new(nx, ny, dx, dy);
    let bed = Bathymetry::from_fn(&grid, |x, _| -3.0 + x / 250.0);
    let (period, width, x) = (10.0, 100.0, 70.0);
    let omega = TAU / period;
    let depth = |x: f64| -bed.b[grid.idx(col(&grid, x), GHOST)];
    let c0 = (G * depth(x)).sqrt();
    let ky = TAU / width;
    // Each module has its own phase, but all grow together. Started one after another, as a pool's
    // are, they would leave a wave running along the line: the start does not wrap around as this
    // domain does, and a wave half as long as the domain is wide has nearly this period here, so
    // it hardly leaves. It made the first gauges 5% uneven.
    let source = FluxSource {
        stand: Stand::Open,
        ..FluxSource::at_wall(x, steady(0.005 * c0, omega, 16.0))
    };
    let row = source.row(0.0, width, 20, period / 20.0);
    let row = row.into_iter().enumerate().map(|(m, mut module)| {
        let lag = omega * m as f64 * period / 20.0;
        module.history = FluxHistory::from_fn(period / 400.0, 16.0 * period, |t| {
            let grown = 0.5 * (1.0 - (PI * (t / (2.0 * period)).min(1.0)).cos());
            let dying = 0.5 * (1.0 - (PI * (16.0 - t / period).min(1.0)).cos());
            grown * dying * 0.005 * c0 * (omega * t - lag).sin()
        });
        module
    });
    let solver = Solver::new(grid, bed.clone())
        .with_periodic_y()
        .with_flux_sources(row)
        .with_sponge(Sponge::new(100, 1.5).edges(true, true, false, false));
    let mut s = State::lake_at_rest(&grid, &bed, 0.0);
    let cells = |x: f64| [(col(&grid, x), GHOST), (col(&grid, x), GHOST + 10)];
    let probes = [cells(140.0), cells(230.0)].concat();
    let out = run_and_analyse(&solver, &mut s, 120.0, omega, (80.0, 120.0), &probes);

    let angle = |x: f64| (ky * (G * depth(x)).sqrt() / omega).asin();
    let expected_lag = ky * 25.0;
    for pair in out.chunks(2) {
        let lag = (pair[0].1 - pair[1].1).rem_euclid(TAU);
        println!("alongshore lag {lag:.4} rad, expected {expected_lag:.4}");
        assert!(
            (lag - expected_lag).abs() < 0.05,
            "k_y not conserved: {lag}"
        );
        assert!(
            (pair[1].0 / pair[0].0 - 1.0).abs() < 0.01,
            "not uniform: {pair:?}"
        );
    }
    // Amplitude from the source to the first gauge and from there to the second: a^2 c cos(theta)
    // stays the same.
    let action = |x: f64| (G * depth(x)).sqrt() * angle(x).cos();
    let half = 0.5 * ky * 5.0;
    let made = 0.005 / angle(x).cos() * half.sin() / half;
    let (first, second) = (out[0].0, out[2].0);
    let (e1, e2) = (
        made * (action(x) / action(140.0)).sqrt(),
        first * (action(140.0) / action(230.0)).sqrt(),
    );
    println!("amplitudes {first:.5} (theory {e1:.5}) and {second:.5} (theory {e2:.5})");
    assert!((first / e1 - 1.0).abs() < 0.02, "{first} against {e1}");
    assert!((second / e2 - 1.0).abs() < 0.02, "{second} against {e2}");
}

#[test]
#[ignore = "slow physics check: cargo test --release -- --include-ignored"]
fn a_tall_wave_sent_at_an_angle_does_not_break_where_it_is_made() {
    // The tallest wave a design may ask for: one that reaches about 0.28 of the total depth where
    // it is made. A solitary wave 1.2 m tall in 4 m of water, sent at 30 degrees by twenty modules
    // of 5 m between side walls.
    let (depth, height, angle) = (4.0, 1.2, PI / 6.0);
    let speed = (G * (depth + height)).sqrt();
    let rate = (3.0 * height / (4.0 * depth * depth * (depth + height))).sqrt() * speed;
    let half = 3.8 / rate;
    let push = FluxHistory::from_fn(0.02, 4.0 * half, |t| {
        speed * height * angle.cos() / (rate * (t - 2.0 * half)).cosh().powi(2)
    });
    let grid = Grid::new(120, 200, 0.5, 0.5);
    let solver = sgn(grid, depth).with_flux_sources(FluxSource::at_wall(0.0, push).row(
        0.0,
        100.0,
        20,
        5.0 * angle.sin() / speed,
    ));
    let mut s = State::lake_at_rest(&grid, &solver.bed, 0.0);
    let (mut tallest, mut breaking) = ((0.0f64, 0.0), (0.0f64, 0.0, 0.0));
    while s.time < 3.0 * half + 100.0 * angle.sin() / speed {
        let dt = solver.stable_dt(&s);
        solver.step(&mut s, dt);
        let indicator = solver.breaking_indicator(&s);
        for j in 0..grid.ny {
            for i in 0..20 {
                let h = s.h[grid.idx(GHOST + i, GHOST + j)];
                let y = (j as f64 + 0.5) * grid.dy;
                if (h - depth) / h > tallest.0 {
                    tallest = ((h - depth) / h, y);
                }
                if indicator[j * grid.nx + i] > breaking.0 {
                    breaking = (indicator[j * grid.nx + i], y, s.time);
                }
            }
        }
    }
    println!("crest over total depth {tallest:.3?} (at y), breaking {breaking:.3?} (at y, t)");
    assert!(tallest.0 > 0.25, "not the tallest wave: {tallest:?}");
    assert_eq!(breaking.0, 0.0, "breaking where it is made: {breaking:?}");
}
