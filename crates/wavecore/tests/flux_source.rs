//! The wave-maker driven by a flux history (`wavecore::flux`), against what a paddle is known to
//! make: the volume it sweeps, the wave height per stroke, the shape of a pulse, and a solitary
//! wave.

mod common;

use std::f64::consts::{PI, TAU};

use common::{col, run_and_analyse};
use wavecore::{
    Bathymetry, Dispersion, FluxHistory, FluxSource, G, GHOST, Grid, Order, Solver, Sponge, Stand,
    State, WaveMaker, linear_wave,
};

/// Shallow water, or SGN, with the scheme each is run with.
fn model(grid: Grid, depth: f64, dispersive: bool) -> Solver {
    let solver = Solver::new(grid, Bathymetry::flat(&grid, depth));
    if dispersive {
        solver
            .with_order(Order::Fifth)
            .with_dispersion(Dispersion::default())
    } else {
        solver
    }
}

/// The surface along the middle row, from west to east.
fn surface(solver: &Solver, s: &State) -> Vec<f64> {
    let g = &solver.grid;
    (GHOST..GHOST + g.nx)
        .map(|i| {
            let k = g.idx(i, GHOST + g.ny / 2);
            s.h[k] + solver.bed.b[k]
        })
        .collect()
}

/// The angular frequency of the wave with this `k h`.
fn omega(kh: f64, depth: f64, dispersive: bool) -> f64 {
    let slower = if dispersive { 1.0 + kh * kh / 3.0 } else { 1.0 };
    kh * (G / (depth * slower)).sqrt()
}

/// Height over stroke of the waves a piston makes in potential flow (Biesel 1951).
fn biesel_piston(kh: f64) -> f64 {
    2.0 * ((2.0 * kh).cosh() - 1.0) / ((2.0 * kh).sinh() + 2.0 * kh)
}

#[test]
fn a_source_adds_exactly_the_volume_its_history_says() {
    // A closed basin: what goes in stays in. The steps land on the history's samples, so the
    // trapezoid rule the time step amounts to is the history's own integral.
    let grid = Grid::new(60, 4, 1.0, 1.0);
    let dt = 0.025;
    let pulse = FluxHistory::from_fn(dt, 40.0, |t| 0.8 * (-(t - 20.0).powi(2) / 16.0).exp());
    let asked = pulse.volume();
    for (stand, x, sides) in [
        (Stand::Wall, 0.0, 1.0),
        (Stand::Wall, 60.0, 1.0),
        (Stand::Open, 30.0, 2.0),
    ] {
        let source = FluxSource {
            stand,
            ..FluxSource::at_wall(x, pulse.clone())
        };
        let solver = model(grid, 4.0, true).with_flux_source(source);
        let mut s = State::lake_at_rest(&grid, &solver.bed, 0.0);
        let before = s.volume(&grid);
        for _ in 0..1700 {
            assert!(solver.stable_dt(&s) >= dt);
            solver.step(&mut s, dt);
        }
        let width = grid.ny as f64 * grid.dy;
        let added = (s.volume(&grid) - before) / width;
        println!(
            "{stand:?} at {x}: off by {:.1e}",
            added / (sides * asked) - 1.0
        );
        assert!(
            (added / (sides * asked) - 1.0).abs() < 1e-8,
            "{stand:?} at {x}: {added} m^2 went in, {asked} asked for on each side"
        );
    }
}

#[test]
fn two_sources_add_up_to_one() {
    // In shallow water, where nothing is solved to a tolerance: SGN's linear solves stop at one, so
    // there the two runs agree only that closely.
    let grid = Grid::new(120, 4, 0.5, 0.5);
    let pulse = |a: f64| FluxHistory::from_fn(0.05, 30.0, |t| a * (PI * t / 30.0).sin().powi(2));
    let run = |sources: &[f64]| {
        let mut solver = model(grid, 4.0, false);
        for a in sources {
            solver = solver.with_flux_source(FluxSource::at_wall(0.0, pulse(*a)));
        }
        let mut s = State::lake_at_rest(&grid, &solver.bed, 0.0);
        for _ in 0..1200 {
            solver.step(&mut s, 0.0125);
        }
        surface(&solver, &s)
    };
    for (one, two) in run(&[0.3]).iter().zip(run(&[0.1, 0.2])) {
        assert!((one - two).abs() < 1e-12, "{one} against {two}");
    }
}

#[test]
#[should_panic(expected = "too abruptly")]
fn a_source_that_starts_at_full_flux_is_refused() {
    let grid = Grid::new(120, 4, 0.5, 0.5);
    let _ = model(grid, 4.0, true).with_flux_source(FluxSource::at_wall(
        0.0,
        FluxHistory::from_fn(0.05, 20.0, |_| 0.5),
    ));
}

#[test]
#[should_panic(expected = "must stand at x = 0")]
fn a_wall_source_away_from_the_wall_is_refused() {
    let grid = Grid::new(120, 4, 0.5, 0.5);
    let _ = model(grid, 4.0, true).with_flux_source(FluxSource::at_wall(
        20.0,
        FluxHistory::from_fn(0.05, 20.0, |t| (PI * t / 20.0).sin().powi(2)),
    ));
}

/// Wave height over stroke, at a gauge two wavelengths out, of a piston moving to and fro in
/// water 3 m deep, on this many cells per wavelength.
fn height_per_stroke(kh: f64, dispersive: bool, stand: Stand, cells: usize) -> f64 {
    let depth = 3.0;
    let omega = omega(kh, depth, dispersive);
    let (period, length) = (
        TAU / omega,
        linear_wave(omega, depth, dispersive).k.recip() * TAU,
    );
    let dx = length / cells as f64;
    let x = if stand == Stand::Wall {
        0.0
    } else {
        2.0 * length
    };
    let grid = Grid::new(
        if stand == Stand::Wall {
            7 * cells
        } else {
            9 * cells
        },
        4,
        dx,
        dx,
    );

    // The stroke grows over three periods, runs for nine and dies down over three.
    let stroke = 0.01;
    let duration = 15.0 * period;
    let position: Vec<f64> = (0..=3000)
        .map(|i| {
            let t = duration * f64::from(i) / 3000.0;
            let edge = (t.min(duration - t) / (3.0 * period)).min(1.0);
            0.5 * stroke * 0.5 * (1.0 - (PI * edge).cos()) * (omega * t).sin()
        })
        .collect();
    let source = FluxSource {
        stand,
        ..FluxSource::at_wall(x, FluxHistory::piston(&position, duration / 3000.0, depth))
    };
    let solver = model(grid, depth, dispersive)
        .with_flux_source(source)
        .with_sponge(Sponge::new(3 * cells / 2, 8.0 / period).edges(x > 0.0, true, false, false));
    let mut s = State::lake_at_rest(&grid, &solver.bed, 0.0);
    let gauge = (col(&grid, x + 2.0 * length), GHOST + 2);
    let window = (8.0 * period, 12.0 * period);
    let out = run_and_analyse(&solver, &mut s, window.1, omega, window, &[gauge]);
    2.0 * out[0].0 / stroke
}

#[test]
fn a_piston_in_shallow_enough_water_makes_waves_kh_times_its_stroke() {
    // One case on coarse cells, quick enough for every push; the full table is below.
    let ratio = height_per_stroke(0.5, true, Stand::Wall, 30);
    println!("kh 0.5 on 30 cells per wavelength: H/S {ratio:.4}");
    assert!((ratio / 0.5 - 1.0).abs() < 0.01, "H/S {ratio} against 0.5");
}

#[test]
#[ignore = "slow physics check: cargo test --release -- --include-ignored"]
fn a_piston_makes_waves_of_the_height_theory_says() {
    // By continuity a piston's waves are `k h` times its stroke high in a depth-averaged model.
    // Potential flow (Biesel) says the same within 0.5% at the `k h` of a pool's waves.
    for kh in [0.3, 0.5, 0.7] {
        for dispersive in [false, true] {
            let ratio = height_per_stroke(kh, dispersive, Stand::Wall, 60);
            println!(
                "kh {kh}, dispersive {dispersive}: H/S {ratio:.4}, theory {kh}, Biesel {:.4}",
                biesel_piston(kh)
            );
            assert!(
                (ratio / kh - 1.0).abs() < 0.01,
                "kh {kh}, dispersive {dispersive}: H/S {ratio} against {kh}"
            );
        }
    }
    let open = height_per_stroke(0.7, true, Stand::Open, 60);
    println!("kh 0.7 from open water: H/S {open:.4}");
    assert!((open / 0.7 - 1.0).abs() < 0.01, "open water: H/S {open}");
}

#[test]
#[ignore = "slow physics check: cargo test --release -- --include-ignored"]
fn a_pulse_has_the_shape_linear_theory_says() {
    // A push shaped as half a sine, 8 s long, small enough to be linear, 40 m down the basin.
    // Theory: each frequency of the flux makes a wave `q / c` high that travels at its own
    // speed, `c` and `k` being SGN's; the surface is their sum.
    let (depth, push, start, gauge) = (4.0, 8.0, 10.0, 40.0);
    let peak = 0.01;
    let q = move |t: f64| {
        let s = (t - start) / push;
        if (0.0..=1.0).contains(&s) {
            peak * (PI * s).sin()
        } else {
            0.0
        }
    };
    let dx = 0.5;
    let grid = Grid::new(500, 4, dx, dx);
    let solver = model(grid, depth, true).with_flux_source(FluxSource::at_wall(
        0.0,
        FluxHistory::from_fn(0.02, 30.0, q),
    ));
    let mut s = State::lake_at_rest(&grid, &solver.bed, 0.0);
    let i = (gauge / dx) as usize;
    let x = (i as f64 + 0.5) * dx;

    let (n, dw) = (800, 0.0025);
    let spectrum: Vec<(f64, f64, f64, f64)> = (0..2000)
        .map(|m| (m as f64 + 0.5) * dw)
        .take_while(|w| w * w * depth / G < 2.7)
        .map(|w| {
            let (mut re, mut im) = (0.0, 0.0);
            for j in 0..n {
                let t = start + push * (f64::from(j) + 0.5) / f64::from(n);
                let v = q(t) * push / f64::from(n);
                re += v * (w * t).cos();
                im -= v * (w * t).sin();
            }
            let wave = linear_wave(w, depth, true);
            (w, wave.k, re / wave.phase_speed, im / wave.phase_speed)
        })
        .collect();
    let theory = |t: f64| {
        spectrum
            .iter()
            .map(|&(w, k, re, im)| {
                let (sin, cos) = (w * t - k * x).sin_cos();
                (re * cos - im * sin) * dw / PI
            })
            .sum::<f64>()
    };

    let (mut top, mut worst) = (0.0f64, (0.0f64, 0.0));
    while s.time < 38.0 {
        let dt = solver.stable_dt(&s).min(0.05);
        solver.step(&mut s, dt);
        let (made, expected) = (surface(&solver, &s)[i], theory(s.time));
        top = top.max(expected);
        if (made - expected).abs() > worst.0 {
            worst = ((made - expected).abs(), s.time);
        }
    }
    println!(
        "pulse: peak {top:.5} m, worst difference {:.2}% of it at {:.1} s",
        100.0 * worst.0 / top,
        worst.1
    );
    assert!(worst.0 < 0.02 * top, "off by {} m of {top}", worst.0);
}

/// Crest and tail, over the target height, of a solitary wave made by pushing what one carries
/// past a point, 30 depths down the basin; and the breaking indicator's highest reading near the
/// source.
fn solitary_wave(ratio: f64) -> (f64, f64, f64) {
    let depth = 4.0;
    let height = ratio * depth;
    let speed = (G * (depth + height)).sqrt();
    let kappa = (3.0 * height / (4.0 * depth * depth * (depth + height))).sqrt();
    let half = 3.8 / (kappa * speed);
    let centre = 2.0 * half;
    let history = FluxHistory::from_fn(0.02, 4.0 * half, |t| {
        speed * height / (kappa * speed * (t - centre)).cosh().powi(2)
    });

    let dx = 0.5;
    let travel = 30.0 * depth;
    let grid = Grid::new(400, 4, dx, dx);
    let solver = model(grid, depth, true).with_flux_source(FluxSource::at_wall(0.0, history));
    let mut s = State::lake_at_rest(&grid, &solver.bed, 0.0);
    let mut breaking = 0.0f64;
    while s.time < centre + travel / speed {
        let dt = solver.stable_dt(&s);
        solver.step(&mut s, dt);
        if s.time < centre + half {
            let near = solver.breaking_indicator(&s);
            breaking = near[..30].iter().fold(breaking, |a, b| a.max(*b));
        }
    }
    let eta = surface(&solver, &s);
    let (at, crest) = eta
        .iter()
        .enumerate()
        .fold((0, 0.0), |m, (i, e)| if *e > m.1 { (i, *e) } else { m });
    let behind = at.saturating_sub((4.0 / kappa / dx) as usize);
    let tail = eta[..behind].iter().fold(0.0f64, |a, b| a.max(b.abs()));
    (crest / height, tail / height, breaking)
}

#[test]
#[ignore = "slow physics check: cargo test --release -- --include-ignored"]
fn a_solitary_wave_leaves_the_wall_whole() {
    // The bounds were set from a trial of the same source before this code was written
    // (docs/pool/plan.md): crest within 3% and, up to 0.2 of the depth, a tail under 6%.
    for ratio in [0.1, 0.2, 0.3] {
        let (crest, tail, breaking) = solitary_wave(ratio);
        println!("a/h {ratio}: crest {crest:.3}, tail {tail:.3}, breaking {breaking:.2}");
        assert!((crest - 1.0).abs() < 0.03, "a/h {ratio}: crest {crest}");
        assert!(
            tail < 0.06 || ratio > 0.2,
            "a/h {ratio}: a tail of {tail} of the wave"
        );
        assert_eq!(breaking, 0.0, "a/h {ratio}: breaking where it is made");
    }
}

#[test]
#[ignore = "slow physics check: cargo test --release -- --include-ignored"]
fn a_flux_source_and_the_swell_maker_make_the_same_waves() {
    // The two wave-makers work out their strength in different ways; for a steady wave in open
    // water they must agree.
    let (depth, period, amplitude) = (4.0, 8.0, 0.01);
    let wave = linear_wave(TAU / period, depth, true);
    let dx = 0.5;
    let grid = Grid::new(500, 4, dx, dx);
    let x = 90.0;
    let base = || {
        model(grid, depth, true).with_sponge(Sponge::new(100, 1.0).edges(true, true, false, false))
    };
    let swell = base().with_wavemaker(WaveMaker {
        x,
        amplitude,
        period,
        angle: 0.0,
        sigma: 3.0,
        ramp_periods: 2.0,
    });
    let flux = FluxHistory::from_fn(0.02, 90.0, |t| {
        let edge = (t.min(90.0 - t) / (2.0 * period)).min(1.0);
        let q = wave.phase_speed * amplitude * (TAU * t / period).sin();
        0.5 * (1.0 - (PI * edge).cos()) * q
    });
    let paddle = base().with_flux_source(FluxSource::open(x, flux));
    let gauge = [(col(&grid, 150.0), GHOST + 2)];
    let measure = |solver: &Solver| {
        let mut s = State::lake_at_rest(&grid, &solver.bed, 0.0);
        run_and_analyse(solver, &mut s, 72.0, TAU / period, (40.0, 72.0), &gauge)[0]
    };
    let (a, b) = (measure(&swell), measure(&paddle));
    println!("swell maker {a:?}, flux source {b:?}");
    assert!((a.0 / b.0 - 1.0).abs() < 0.005, "{} and {}", a.0, b.0);
    let lag = (a.1 - b.1 + PI).rem_euclid(TAU) - PI;
    assert!(lag.abs() < 0.02, "{lag} rad apart");
}
