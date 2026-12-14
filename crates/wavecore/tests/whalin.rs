//! Verification ladder: waves focused by a shaped floor, against a laboratory experiment.
//!
//! Whalin (1971) sent regular waves down a tank 6.096 m wide, over a floor whose depth lines are
//! half circles: 0.4572 m of water, then a slope of 1:25 up to 0.1524 m. The floor works as a lens.
//! It turns the waves towards the middle of the tank, where they grow and pass energy on to their
//! second and third harmonics. He measured the three along the centreline.
//!
//! His 2 s and 3 s waves are run here (`kh` 0.74 and 0.47 in the deep part). His 1 s waves have
//! `kh` 1.9, past what the wave-maker makes and the equations carry well.

// The other tests use the rest of it.
#[allow(dead_code)]
mod common;

use std::f64::consts::{PI, TAU};

use common::Harmonic;
use wavecore::{
    Bathymetry, Dispersion, FluxHistory, FluxSource, GHOST, Grid, Order, Solver, Sponge, State,
    linear_wave,
};

/// The tank, m: its width, the two depths, where the slope starts on the centreline, and where the
/// absorber at the far end starts (crushed rock on a slope of 1:14, which is not modelled).
const WIDTH: f64 = 6.096;
const DEEP: f64 = 0.4572;
const SHALLOW: f64 = 0.1524;
const SLOPE_STARTS: f64 = 7.62;
const ABSORBER: f64 = 21.336;

/// Still-water depth at `x` along the tank and `y` across it (Whalin 1972, equation 8).
fn depth(x: f64, y: f64) -> f64 {
    let arc = (y * (WIDTH - y)).max(0.0).sqrt();
    let up = (x - (SLOPE_STARTS + 0.5 * WIDTH - arc)) / 25.0;
    (DEEP - up).clamp(SHALLOW, DEEP)
}

/// `(x, amplitude)` of one harmonic along the centreline, from the wave-maker on.
type Line = Vec<(f64, f64)>;

fn measured(period: f64, harmonic: usize) -> Line {
    include_str!("data/whalin1971_centreline.dat")
        .lines()
        .filter(|l| !l.starts_with('#'))
        .filter_map(|l| {
            let v: Vec<f64> = l.split_whitespace().map(|s| s.parse().unwrap()).collect();
            (v[0] == period && v[1] == harmonic as f64).then_some((v[2], v[3]))
        })
        .collect()
}

/// The value at `x`, linear between the two either side.
fn at(line: &Line, x: f64) -> f64 {
    let k = line
        .partition_point(|&(xi, _)| xi < x)
        .clamp(1, line.len() - 1);
    let ((x0, a0), (x1, a1)) = (line[k - 1], line[k]);
    a0 + (a1 - a0) * (x - x0) / (x1 - x0)
}

/// The mean of each three neighbours: single gauges scatter by 10% and more.
fn smoothed(line: &Line) -> Line {
    line.windows(3)
        .map(|w| (w[1].0, w.iter().map(|p| p.1).sum::<f64>() / w.len() as f64))
        .collect()
}

fn peak(line: &Line) -> (f64, f64) {
    *line.iter().max_by(|a, b| a.1.total_cmp(&b.1)).unwrap()
}

/// The three harmonics along the centreline over the five periods from 40 s on, when the waves have
/// settled, and the most any of them changed by from the five periods before, m.
///
/// Both the tank and the wave are symmetric, so this is half of the tank with a wall down the
/// middle, on square cells `cells` to the half.
fn tank(period: f64, amplitude: f64, cells: usize) -> ([Line; 3], f64) {
    let dx = 0.5 * WIDTH / cells as f64;
    let omega = TAU / period;
    let length = |h: f64| TAU / linear_wave(omega, h, true).k;
    // Open water behind the wave-maker at x = 0 and past the gauges, and a sponge beyond each.
    let west = ((1.5 * length(DEEP) + 1.0) / dx).ceil();
    let east = ((23.0 + 1.5 * length(DEEP)) / dx).ceil();
    let x0 = west * dx;
    let grid = Grid::new((west + east) as usize, cells, dx, dx);
    let bed = Bathymetry::from_fn(&grid, |x, y| -depth(x - x0, y));

    let settle = (40.0 / period).round() * period;
    let end = settle + 5.0 * period;
    let push = amplitude * linear_wave(omega, DEEP, true).phase_speed;
    // It grows over three periods, and has not started to die down when the run ends.
    let ramp = 3.0 * period;
    let stop = end + ramp;
    let history = FluxHistory::from_fn(0.02, stop, |t| {
        let edge = (t.min(stop - t) / ramp).min(1.0);
        push * 0.5 * (1.0 - (PI * edge).cos()) * (omega * t).sin()
    });
    let sponge = Sponge::new((1.5 * length(DEEP) / dx) as usize, 8.0 / period)
        .edges(true, true, false, false);
    let solver = Solver::new(grid, bed)
        .with_order(Order::Fifth)
        .with_dispersion(Dispersion::default())
        .with_flux_source(FluxSource::open(x0, history))
        .with_sponge(sponge);

    let mut s = State::lake_at_rest(&grid, &solver.bed, 0.0);
    // A whole number of equal steps to the period, so that the harmonics are exact.
    let steps = (period / (0.85 * solver.stable_dt(&s))).ceil() as usize;
    let dt = period / steps as f64;
    let j = GHOST + cells - 1;
    let windows = [
        (settle - 5.0 * period, settle),
        (settle, settle + 5.0 * period),
    ];
    let mut found: Vec<Harmonic> = windows
        .iter()
        .flat_map(|w| (1..=3).map(|n| (n, (w.0 + 0.5 * dt, w.1 + 0.5 * dt))))
        .map(|(n, w)| Harmonic::new(f64::from(n) * omega, w, grid.nx))
        .collect();
    let mut eta = vec![0.0; grid.nx];
    for n in 1..=steps * (end / period).round() as usize {
        if n % steps == 0 {
            assert!(solver.stable_dt(&s) >= dt, "the step is too long");
        }
        solver.step(&mut s, dt);
        for (i, e) in eta.iter_mut().enumerate() {
            let k = grid.idx(GHOST + i, j);
            *e = s.h[k] + solver.bed.b[k];
        }
        for h in &mut found {
            h.record(n as f64 * dt, dt, &eta);
        }
    }
    let lines: Vec<Line> = found
        .iter()
        .map(|h| {
            h.result()
                .iter()
                .enumerate()
                .map(|(i, r)| ((i as f64 + 0.5) * dx - x0, r.0))
                .collect()
        })
        .collect();
    let changed = (0..3)
        .flat_map(|n| lines[n].iter().zip(&lines[n + 3]))
        .filter(|(a, _)| (0.0..ABSORBER).contains(&a.0))
        .map(|(a, b)| (a.1 - b.1).abs())
        .fold(0.0, f64::max);
    let mut last = lines.into_iter().skip(3);
    ([(); 3].map(|()| last.next().unwrap()), changed)
}

/// Bounds, set before the first run:
///
/// - the waves have settled: no harmonic changes by more than 2% of the incident amplitude from five
///   periods to the next five;
/// - the first harmonic's peak along the centreline is within 10% of the measured one, and within
///   half a wavelength of its place (the plan's bounds), both taken from the mean of three
///   neighbouring gauges;
/// - the second harmonic's peak is within 25%: published models miss it by about that, high at 2 s
///   and low at 3 s;
/// - each harmonic is within 15% of the first one's measured peak, as the root mean square over the
///   gauges seaward of the absorber.
fn check(period: f64, amplitude: f64, cells: usize) {
    let (model, changed) = tank(period, amplitude, cells);
    println!(
        "{period} s, {cells} cells: changed by {:.1}% of the incident wave between windows",
        100.0 * changed / amplitude
    );
    let lab: Vec<Line> = (1..=3)
        .map(|n| {
            let mut line = measured(period, n);
            line.retain(|p| p.0 < ABSORBER);
            line
        })
        .collect();
    let same: Vec<Line> = (0..3)
        .map(|n| lab[n].iter().map(|p| (p.0, at(&model[n], p.0))).collect())
        .collect();
    let tops: Vec<[(f64, f64); 2]> = (0..3)
        .map(|n| [peak(&smoothed(&lab[n])), peak(&smoothed(&same[n]))])
        .collect();
    let shelf = TAU / linear_wave(TAU / period, SHALLOW, true).k;
    let mut rms = [0.0; 3];
    for n in 0..3 {
        let sum: f64 = lab[n]
            .iter()
            .zip(&same[n])
            .map(|(a, b)| (a.1 - b.1).powi(2))
            .sum();
        rms[n] = (sum / lab[n].len() as f64).sqrt() / tops[0][0].1;
        let [(xl, l), (xm, m)] = tops[n];
        println!(
            "  harmonic {}: peak {:.2} mm at {xm:.2} m, lab {:.2} mm at {xl:.2} m ({:+.1}%); rms \
             {:.1}% of the first's peak",
            n + 1,
            1e3 * m,
            1e3 * l,
            100.0 * (m / l - 1.0),
            100.0 * rms[n]
        );
    }
    for x in (0..=22).map(f64::from) {
        let row: Vec<String> = (0..3)
            .map(|n| format!("{:6.2}", 1e3 * at(&model[n], x)))
            .collect();
        println!("  x {x:4.1} m: {} mm", row.join(" "));
    }
    assert!(changed < 0.02 * amplitude, "not settled: {changed} m");
    let [(xl, l), (xm, m)] = tops[0];
    assert!((m / l - 1.0).abs() < 0.10, "first harmonic {m}, lab {l}");
    assert!((xm - xl).abs() < 0.5 * shelf, "peak at {xm} m, lab {xl}");
    let [(_, l), (_, m)] = tops[1];
    assert!((m / l - 1.0).abs() < 0.25, "second harmonic {m}, lab {l}");
    for (n, r) in rms.iter().enumerate() {
        assert!(*r < 0.15, "harmonic {}: {r} off", n + 1);
    }
}

#[test]
fn the_floor_is_whalins() {
    // Figure 1 and equation 8 of his 1972 paper: the depth lines on the centreline and at a wall.
    let middle = 0.5 * WIDTH;
    for (x, y, h) in [
        (7.62, middle, DEEP),
        (15.24, middle, SHALLOW),
        (10.668, 0.0, DEEP),
        (18.288, WIDTH, SHALLOW),
        (11.43, middle, 0.3048),
        (21.0, 1.0, SHALLOW),
        (2.0, 1.0, DEEP),
    ] {
        assert!(
            (depth(x, y) - h).abs() < 1e-9,
            "{} at {x}, {y}",
            depth(x, y)
        );
    }
    // The gauges left a gap from 11.7 to 13.9 m.
    for period in [2.0, 3.0] {
        for n in 1..=3 {
            let line = measured(period, n);
            assert!(line.len() > 20 && line.len() <= 39);
            assert!(line.iter().all(|p| !(12.0..13.6).contains(&p.0)));
        }
    }
}

#[test]
#[ignore = "slow physics check: cargo test --release -- --include-ignored"]
fn whalins_2_s_waves_focus_as_he_measured() {
    check(2.0, 0.0075, 61);
}

#[test]
#[ignore = "slow physics check: cargo test --release -- --include-ignored"]
fn whalins_3_s_waves_focus_as_he_measured() {
    check(3.0, 0.0068, 61);
}
