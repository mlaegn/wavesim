//! A wave-maker driven by what its paddle does: a line of mass source whose strength follows a
//! history of the volume pushed into the water.
//!
//! To a depth-averaged model a wave-maker is one number, the volume it pushes per second per
//! metre of its width, `q(t)` in m^2/s. A piston moving at `U` in water `h` deep pushes `h U`, a
//! flap hinged at the bed with its top moving at `U` pushes `h U / 2`, a plunger or an air
//! chamber its plan area times its speed. So one source serves all of them.
//!
//! A real paddle pushes the flux through a wall, which makes a wave of amplitude `q / c` (by
//! continuity, with `c` the phase speed). A mass source inside the water makes one of `Q / c_g`
//! (with `c_g` the group speed), as [`crate::WaveMaker`] has it. The two differ by `c_g / c` at
//! each frequency, and a source of width `sigma` loses `exp(-k^2 sigma^2 / 2)` of it, so the
//! history is corrected once, at setup, frequency by frequency.

use std::f64::consts::{PI, TAU};

use crate::forcing::linear_wave;
use crate::grid::Grid;
use crate::solver::G;

/// `k h` up to which a wave is made as asked. Past it the flux fades out, to nothing at
/// [`KH_CUT`]: waves that short are not ones the depth-averaged equations carry well, and at
/// `omega^2 h / g = 3` the dispersive ones stop carrying them at all.
pub const KH_FULL: f64 = 1.5;

/// `k h` from which no wave is made. See [`KH_FULL`].
pub const KH_CUT: f64 = 2.0;

/// How far the flux a source can make may stray from the history, as a share of the history's
/// largest value, before the source is refused. See [`FluxSource::loss`].
pub const MAX_LOSS: f64 = 0.1;

/// Width of a source in still-water depths unless said otherwise. Much narrower than half a
/// depth and a tall wave is so steep where it is made that the breaking switch comes on there.
pub const SIGMA_DEPTHS: f64 = 0.75;

/// Volume pushed into the water per second and per metre of wave-maker, in m^2/s, sampled every
/// `dt` seconds from time zero. Between samples it is a straight line, outside them zero.
#[derive(Clone, Debug, PartialEq)]
pub struct FluxHistory {
    /// Time between samples, in seconds.
    pub dt: f64,
    /// The samples, in m^2/s. Positive pushes water in.
    pub q: Vec<f64>,
}

impl FluxHistory {
    /// `q(t)` sampled every `dt` from 0 to `duration`.
    pub fn from_fn(dt: f64, duration: f64, q: impl Fn(f64) -> f64) -> Self {
        assert!(dt > 0.0 && duration >= dt, "a history needs two samples");
        let n = (duration / dt).round() as usize;
        Self {
            dt,
            q: (0..=n).map(|i| q(i as f64 * dt)).collect(),
        }
    }

    /// What a piston pushes in still water `depth` deep, from its position in metres every `dt`
    /// seconds: `h dX/dt`, as if the whole face moved together.
    pub fn piston(stroke: &[f64], dt: f64, depth: f64) -> Self {
        Self {
            dt,
            q: rate(stroke, dt).map(|u| depth * u).collect(),
        }
    }

    /// What a flap hinged at the bed pushes, from the position of its top at the still surface:
    /// half of what a [`FluxHistory::piston`] does.
    pub fn flap(stroke: &[f64], dt: f64, depth: f64) -> Self {
        Self::piston(stroke, dt, 0.5 * depth)
    }

    /// The flux at time `t`.
    pub fn at(&self, t: f64) -> f64 {
        let s = t / self.dt;
        if s < 0.0 || s > (self.q.len() - 1) as f64 {
            return 0.0;
        }
        let i = (s as usize).min(self.q.len() - 2);
        let f = s - i as f64;
        self.q[i] * (1.0 - f) + self.q[i + 1] * f
    }

    /// The whole volume pushed in, per metre of wave-maker, in m^2.
    pub fn volume(&self) -> f64 {
        let ends = 0.5 * (self.q[0] + self.q[self.q.len() - 1]);
        (self.q.iter().sum::<f64>() - ends) * self.dt
    }
}

/// `dX/dt` at each sample: central differences, one-sided at the ends.
fn rate(x: &[f64], dt: f64) -> impl Iterator<Item = f64> + '_ {
    assert!(x.len() >= 2, "a stroke needs two samples");
    (0..x.len()).map(move |i| {
        let (lo, hi) = (i.saturating_sub(1), (i + 1).min(x.len() - 1));
        (x[hi] - x[lo]) / ((hi - lo) as f64 * dt)
    })
}

/// Where a [`FluxSource`] stands.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Stand {
    /// Against the domain's west or east wall, as a paddle in a pool's end: the wall turns the
    /// half that would leave the other way, so everything pushed goes into the water. Waves that
    /// come back reflect off it, as off a paddle standing still.
    Wall,
    /// In open water: each side gets the history's flux, so twice as much goes in. Put a
    /// [`crate::Sponge`] behind it.
    Open,
}

/// A line of mass source along constant `x` that pushes water in as a [`FluxHistory`] says. Each
/// side it faces gets the wave a paddle pushing that flux would make.
///
/// The history should start and end at rest: one that jumps holds waves too short for the model,
/// and a source that would stray from it by more than [`MAX_LOSS`] is refused.
#[derive(Clone, Debug)]
pub struct FluxSource {
    /// Position of the line in metres. For [`Stand::Wall`], the wall's.
    pub x: f64,
    /// Standard deviation of its Gaussian profile, in still-water depths.
    pub sigma_depths: f64,
    pub stand: Stand,
    pub history: FluxHistory,
}

impl FluxSource {
    /// A wave-maker in the wall at `x`, [`SIGMA_DEPTHS`] wide.
    pub fn at_wall(x: f64, history: FluxHistory) -> Self {
        Self {
            x,
            sigma_depths: SIGMA_DEPTHS,
            stand: Stand::Wall,
            history,
        }
    }

    /// A wave-maker in open water at `x`, [`SIGMA_DEPTHS`] wide.
    pub fn open(x: f64, history: FluxHistory) -> Self {
        Self {
            stand: Stand::Open,
            ..Self::at_wall(x, history)
        }
    }

    /// How far the flux strays from the history once the waves too short for `depth` metres of
    /// still water are left out (past [`KH_FULL`]): the largest difference at any time, as a share
    /// of the history's largest value. Above [`MAX_LOSS`] the solver refuses the source.
    pub fn loss(&self, depth: f64, dispersive: bool) -> f64 {
        correct(&self.history, depth, self.sigma_depths * depth, dispersive).loss
    }
}

/// A history corrected for the depth and the source's width.
struct Corrected {
    history: FluxHistory,
    loss: f64,
}

/// Multiply each frequency of `history` by `c_g / c` and by `exp(k^2 sigma^2 / 2)`, and fade out
/// the ones past [`KH_FULL`]. The volume pushed in is frequency zero, which both leave alone.
///
/// The correction reaches a little before and after each moment, so the history is set in still
/// water on both sides first. What falls before time zero cannot be made; it is as small as the
/// loss is, since the history is zero there.
fn correct(history: &FluxHistory, depth: f64, sigma: f64, dispersive: bool) -> Corrected {
    let (dt, q) = (history.dt, &history.q);
    let cut = omega_at(KH_CUT, depth, dispersive);
    let pad = (4.0 * TAU / cut / dt).ceil() as usize;
    let n = q.len() + 2 * pad;
    assert!(
        PI / dt > cut,
        "a flux history sampled every {dt} s is too coarse for {depth} m of water"
    );

    let mut out = vec![0.0; n];
    // The history with the short waves faded out and nothing else done to it.
    let mut kept = vec![0.0; n];
    for m in 0..=n / 2 {
        let omega = TAU * m as f64 / (n as f64 * dt);
        if omega >= cut {
            break;
        }
        // `m i` turns of the circle over `n`, kept whole so that long histories stay exact.
        let angle = |i: usize| TAU * ((m * (i + pad)) % n) as f64 / n as f64;
        let (mut re, mut im) = (0.0, 0.0);
        for (i, v) in q.iter().enumerate() {
            let (s, c) = angle(i).sin_cos();
            re += v * c;
            im -= v * s;
        }
        let (gain, fade) = if m == 0 {
            (1.0, 1.0)
        } else {
            let wave = linear_wave(omega, depth, dispersive);
            let kh = wave.k * depth;
            let fade = if kh <= KH_FULL {
                1.0
            } else {
                0.5 * (1.0 + (PI * (kh - KH_FULL) / (KH_CUT - KH_FULL)).cos())
            };
            let widen = (0.5 * (wave.k * sigma).powi(2)).exp();
            (wave.group_speed / wave.phase_speed * widen, fade)
        };
        // Each frequency but zero (and the last, when `n` is even) stands for two, +m and -m.
        let twice = if m == 0 || 2 * m == n { 1.0 } else { 2.0 };
        let scale = twice * fade / n as f64;
        for (i, (o, k)) in out.iter_mut().zip(&mut kept).enumerate() {
            let (s, c) = (TAU * ((m * i) % n) as f64 / n as f64).sin_cos();
            let v = scale * (re * c - im * s);
            *o += gain * v;
            *k += v;
        }
    }

    let asked = |i: usize| i.checked_sub(pad).and_then(|i| q.get(i)).unwrap_or(&0.0);
    let largest = q.iter().fold(0.0f64, |a, q| a.max(q.abs()));
    let astray = (0..n).fold(0.0f64, |a, i| a.max((kept[i] - asked(i)).abs()));
    let loss = if largest > 0.0 { astray / largest } else { 0.0 };
    Corrected {
        history: FluxHistory {
            dt,
            q: out.split_off(pad),
        },
        loss,
    }
}

/// Angular frequency of the wave with the given `k h`, the inverse of [`linear_wave`].
fn omega_at(kh: f64, depth: f64, dispersive: bool) -> f64 {
    let slower = if dispersive { 1.0 + kh * kh / 3.0 } else { 1.0 };
    kh * (G / (depth * slower)).sqrt()
}

/// A [`FluxSource`] resolved against a grid and a still-water depth.
pub(crate) struct FluxDrive {
    /// Share of the flux that lands in each interior column, per metre of `x`.
    profile: Vec<f64>,
    history: FluxHistory,
}

impl FluxDrive {
    pub(crate) fn new(spec: &FluxSource, grid: &Grid, still_depth: f64, dispersive: bool) -> Self {
        assert!(still_depth > 0.0, "a flux source must sit in water");
        assert!(
            spec.sigma_depths > 0.0 && spec.history.dt > 0.0 && spec.history.q.len() >= 2,
            "a flux source needs a width and a history"
        );
        let length = grid.nx as f64 * grid.dx;
        let sides = match spec.stand {
            Stand::Wall => {
                assert!(
                    spec.x.abs() < 1e-9 * length || (spec.x - length).abs() < 1e-9 * length,
                    "a source at a wall must stand at x = 0 or x = {length}, not {}",
                    spec.x
                );
                1.0
            }
            Stand::Open => 2.0,
        };
        let sigma = spec.sigma_depths * still_depth;
        let Corrected { history, loss } = correct(&spec.history, still_depth, sigma, dispersive);
        assert!(
            loss <= MAX_LOSS,
            "a source in {still_depth} m of water would stray from this flux history by {:.0}% of \
             its largest value: it starts, stops or changes too abruptly",
            100.0 * loss
        );
        let mut profile: Vec<f64> = (0..grid.nx)
            .map(|i| {
                let x = (i as f64 + 0.5) * grid.dx;
                (-(x - spec.x).powi(2) / (2.0 * sigma * sigma)).exp()
            })
            .map(|p| if p < 1e-12 { 0.0 } else { p })
            .collect();
        // Over the cells it lands in, so that exactly the history's volume goes in.
        let total = profile.iter().sum::<f64>() * grid.dx;
        assert!(total > 0.0, "a flux source must stand inside the domain");
        for p in &mut profile {
            *p *= sides / total;
        }
        Self { profile, history }
    }

    /// The flux at time `t`, to be spread with [`FluxDrive::share`].
    pub(crate) fn flux(&self, t: f64) -> f64 {
        self.history.at(t)
    }

    /// The share of the flux that lands in interior column `i`, per metre.
    pub(crate) fn share(&self, i: usize) -> f64 {
        self.profile[i]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A burst of a wave of angular frequency `omega` with smooth ends.
    fn burst(omega: f64, duration: f64) -> FluxHistory {
        FluxHistory::from_fn(0.02, duration, |t| {
            (PI * t / duration).sin().powi(2) * (omega * t).sin()
        })
    }

    #[test]
    fn each_frequency_gets_its_own_correction() {
        // In the middle of a long burst the correction is that of a steady wave.
        let (h, sigma) = (3.0, 1.5);
        for kh in [0.3, 0.7, 1.2] {
            for dispersive in [false, true] {
                let omega = omega_at(kh, h, dispersive);
                let duration = 40.0 * TAU / omega;
                let out = correct(&burst(omega, duration), h, sigma, dispersive);
                let expected = (0.5 * (kh * sigma / h).powi(2)).exp()
                    / if dispersive { 1.0 + kh * kh / 3.0 } else { 1.0 };
                let middle = (out.history.q.len() * 3 / 10)..(out.history.q.len() / 2);
                let peak = out.history.q[middle].iter().fold(0.0f64, |a, b| a.max(*b));
                assert!(
                    (peak / expected - 1.0).abs() < 0.01,
                    "kh {kh}, dispersive {dispersive}: gain {peak} against {expected}"
                );
                assert!(out.loss < 1e-3, "kh {kh}: lost {}", out.loss);
            }
        }
    }

    #[test]
    fn the_correction_keeps_the_volume() {
        let pulse = FluxHistory::from_fn(0.02, 40.0, |t| 3.0 * (-(t - 20.0).powi(2) / 16.0).exp());
        let out = correct(&pulse, 4.0, 3.0, true);
        let (before, after) = (pulse.volume(), out.history.volume());
        assert!((after / before - 1.0).abs() < 1e-6, "{before} -> {after}");
    }

    #[test]
    fn what_a_source_cannot_make_counts_as_lost() {
        let source = |q: &dyn Fn(f64) -> f64| {
            FluxSource::at_wall(0.0, FluxHistory::from_fn(0.02, 40.0, q)).loss(4.0, true)
        };
        // A slow pulse is all made; a wave past the limit not at all; nor is a jump, however long
        // the history after it.
        assert!(source(&|t| (-(t - 20.0).powi(2) / 16.0).exp()) < 1e-3);
        assert!(source(&|t| (PI * t / 40.0).sin().powi(2) * (3.0 * t).sin()) > 0.9);
        assert!(source(&|_| 1.0) > 0.3);
        // A push shaped as half a sine, 8 s long, has corners but no jumps: it passes.
        let half_sine = source(&|t| (PI * ((t - 10.0) / 8.0).clamp(0.0, 1.0)).sin());
        assert!(half_sine < MAX_LOSS, "{half_sine}");
    }

    #[test]
    fn paddles_push_what_they_sweep() {
        let stroke: Vec<f64> = (0..=1000)
            .map(|i| 1.0 - (PI * f64::from(i) / 1000.0).cos())
            .collect();
        let (piston, flap) = (
            FluxHistory::piston(&stroke, 0.01, 4.0),
            FluxHistory::flap(&stroke, 0.01, 4.0),
        );
        // A stroke of 2 m in 4 m of water sweeps 8 m^2, a flap half of it.
        assert!((piston.volume() - 8.0).abs() < 1e-3, "{}", piston.volume());
        assert!((flap.volume() - 4.0).abs() < 1e-3, "{}", flap.volume());
        assert_eq!(piston.at(-0.1), 0.0);
        assert_eq!(piston.at(10.1), 0.0);
        assert!((piston.at(5.0) - 4.0 * PI / 10.0).abs() < 1e-3);
    }
}
