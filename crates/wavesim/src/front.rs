//! When a wave's front reaches each cell, and when it grows steep there, for a wave that passes
//! once. Both are read at every step and placed between steps, since frames are far too coarse:
//! how fast a wave peels is a difference of a few tenths of a second.

use wavecore::{Bathymetry, Grid, State};

/// Water shallower than this has no front to speak of: the film at a run-up's edge.
const THIN: f64 = 0.05;

/// The first time, per interior cell (row-major, `y` outer), that a front arrives and that it is
/// steep, and how high the surface then gets. NaN where that has not happened.
///
/// Arrival is not taken at the highest surface. On a steep bed a crest spreads out and lags while
/// its front runs on, and what the shore sends back comes later and can be higher.
pub struct Fronts {
    grid: Grid,
    rise: f64,
    steepness: f64,
    /// The time of the last record and what it found: the surface, and the slope where it rose.
    before: Option<f64>,
    surface: Vec<f64>,
    slope: Vec<f64>,
    arrival: Vec<f64>,
    steep: Vec<f64>,
    crest: Vec<f64>,
    /// Whether the first wave has been and gone.
    passed: Vec<bool>,
}

impl Fronts {
    /// A front arrives when the surface has risen `rise` metres above still water, or on land
    /// above the ground. It is steep when its slope passes `steepness` while the surface rises:
    /// 0.577 is 30 degrees.
    pub fn new(grid: Grid, rise: f64, steepness: f64) -> Self {
        assert!(rise > 0.0 && steepness > 0.0);
        let cells = grid.nx * grid.ny;
        Self {
            grid,
            rise,
            steepness,
            before: None,
            surface: vec![0.0; cells],
            slope: vec![0.0; cells],
            arrival: vec![f64::NAN; cells],
            steep: vec![f64::NAN; cells],
            crest: vec![f64::NAN; cells],
            passed: vec![false; cells],
        }
    }

    /// Look at the water as it is at `s.time`, with still water at zero: once before the first
    /// step, then after every one.
    pub fn record(&mut self, bed: &Bathymetry, s: &State) {
        let g = self.grid;
        let Some((i0, j0)) = g.interior().next() else {
            return;
        };
        let (i1, j1) = (i0 + g.nx - 1, j0 + g.ny - 1);
        let eta = |i: usize, j: usize| {
            let k = g.idx(i, j);
            s.h[k] + bed.b[k]
        };
        for (n, (i, j)) in g.interior().enumerate() {
            let depth = s.h[g.idx(i, j)];
            let surface = eta(i, j);
            let rising = self.before.is_some() && surface > self.surface[n];
            let slope = if rising && depth >= THIN {
                // At the edges the surface is mirrored, as at a wall.
                let x = eta((i + 1).min(i1), j) - eta((i - 1).max(i0), j);
                let y = eta(i, (j + 1).min(j1)) - eta(i, (j - 1).max(j0));
                (0.5 * x / g.dx).hypot(0.5 * y / g.dy)
            } else {
                0.0
            };
            // Over sea the surface above still water; over land, where the ground is above that,
            // the depth. Whichever it is, it is the smaller.
            let risen = surface.min(depth);
            let risen_before = self.surface[n].min(self.surface[n] + depth - surface);
            let when = |was: f64, is: f64, mark: f64| match self.before {
                Some(t) if was < mark => t + (mark - was) / (is - was) * (s.time - t),
                _ => s.time,
            };
            if self.arrival[n].is_nan() && risen >= self.rise {
                self.arrival[n] = when(risen_before, risen, self.rise);
            }
            if !self.arrival[n].is_nan() && !self.passed[n] {
                if risen >= self.rise {
                    self.crest[n] = self.crest[n].max(surface);
                } else {
                    self.passed[n] = true;
                }
            }
            if self.steep[n].is_nan() && slope >= self.steepness {
                self.steep[n] = when(self.slope[n], slope, self.steepness);
            }
            self.surface[n] = surface;
            self.slope[n] = slope;
        }
        self.before = Some(s.time);
    }

    /// When the front arrived in each cell, in seconds; NaN where it has not.
    pub fn arrival(&self) -> &[f64] {
        &self.arrival
    }

    /// When the front was first steep in each cell, in seconds; NaN where it has not been.
    pub fn steep(&self) -> &[f64] {
        &self.steep
    }

    /// The highest the surface got in each cell while the first wave passed, in metres above still
    /// water: from its arrival until the surface fell back below the mark it arrived by. What the
    /// shore sends back later does not count. NaN where no wave has arrived.
    pub fn crest(&self) -> &[f64] {
        &self.crest
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Run `surface(x, y, t)` over a bed past a [`Fronts`], in steps of `dt`.
    fn watch(
        grid: Grid,
        bed: &Bathymetry,
        (rise, steepness): (f64, f64),
        (steps, dt): (u32, f64),
        surface: impl Fn(f64, f64, f64) -> f64,
    ) -> Fronts {
        let mut fronts = Fronts::new(grid, rise, steepness);
        let mut s = State::zeros(&grid);
        for step in 0..=steps {
            s.time = f64::from(step) * dt;
            for (i, j) in grid.interior() {
                let k = grid.idx(i, j);
                let (x, y) = grid.centre(i, j);
                s.h[k] = (surface(x, y, s.time) - bed.b[k]).max(0.0);
            }
            fronts.record(bed, &s);
        }
        fronts
    }

    #[test]
    fn a_plane_wave_arrives_when_it_should_and_its_arrivals_point_along_its_path() {
        // A 1.2 m crest going off at 30 degrees at 7 m/s, seen by its front at 0.6 m.
        let grid = Grid::new(80, 60, 0.5, 0.5);
        let bed = Bathymetry::flat(&grid, 4.0);
        let (speed, kappa) = (7.0, 0.1);
        let (sin, cos) = 30f64.to_radians().sin_cos();
        let fronts = watch(grid, &bed, (0.6, 9.0), (700, 0.02), |x, y, t| {
            1.2 / (kappa * (x * cos + y * sin - speed * (t - 5.0)))
                .cosh()
                .powi(2)
        });
        // The front is half as high as the crest this far ahead of it.
        let ahead = 2f64.sqrt().acosh() / kappa;
        for (n, (i, j)) in grid.interior().enumerate() {
            let (x, y) = grid.centre(i, j);
            let expected = 5.0 + (x * cos + y * sin - ahead) / speed;
            let t = fronts.arrival()[n];
            assert!(
                (t - expected).abs() < 1e-3,
                "({x}, {y}): {t}, not {expected}"
            );
        }
        let t = |i: usize, j: usize| fronts.arrival()[j * grid.nx + i];
        let (tx, ty) = (
            (t(41, 30) - t(39, 30)) / (2.0 * grid.dx),
            (t(40, 31) - t(40, 29)) / (2.0 * grid.dy),
        );
        assert!((tx.hypot(ty) * speed - 1.0).abs() < 0.01, "{tx}, {ty}");
        assert!((ty.atan2(tx).to_degrees() - 30.0).abs() < 0.5, "{tx}, {ty}");
        assert!(fronts.steep().iter().all(|t| t.is_nan()));
    }

    #[test]
    fn a_front_is_steep_from_the_moment_it_passes_the_mark_and_only_while_rising() {
        // A slope that steepens by 0.1 every second everywhere, on water that rises: it passes
        // 0.577 at 5.77 s, between two steps. The same slope on falling water is a wave's back.
        let grid = Grid::new(20, 8, 0.5, 0.5);
        let bed = Bathymetry::flat(&grid, 50.0);
        let run = |rate: f64| {
            watch(grid, &bed, (90.0, 0.577), (40, 0.25), move |x, _, t| {
                rate * t - 0.1 * t * x
            })
        };
        let (front, back) = (run(2.0), run(-2.0));
        for (n, (i, _)) in grid.interior().enumerate() {
            // Half of the slope is missing at the mirrored edges.
            if i == 3 || i == grid.nx + 2 {
                continue;
            }
            let t = front.steep()[n];
            assert!((t - 5.77).abs() < 1e-9, "cell {n}: {t}");
            assert!(back.steep()[n].is_nan());
        }
    }

    #[test]
    fn the_crest_is_the_first_wave_s_and_not_a_taller_one_s_after_it() {
        let grid = Grid::new(20, 4, 0.5, 0.5);
        let bed = Bathymetry::flat(&grid, 4.0);
        let hump = |t: f64, height: f64| height * (1.0 - t * t).max(0.0);
        let fronts = watch(grid, &bed, (0.4, 9.0), (100, 0.1), |_, _, t| {
            hump(t - 3.0, 1.0) + hump(t - 7.0, 1.5)
        });
        for (crest, arrival) in fronts.crest().iter().zip(fronts.arrival()) {
            assert!((crest - 1.0).abs() < 1e-9, "{crest}");
            assert!(*arrival < 3.0);
        }
    }

    #[test]
    fn on_land_a_front_rises_above_the_ground() {
        // A beach from 1 m below still water to 1 m above it, flooded at 0.2 m/s.
        let grid = Grid::new(20, 4, 1.0, 1.0);
        let bed = Bathymetry::from_fn(&grid, |x, _| -1.0 + 0.1 * x);
        let fronts = watch(grid, &bed, (0.3, 9.0), (80, 0.1), |_, _, t| 0.2 * t);
        for (n, (i, j)) in grid.interior().enumerate() {
            let ground = bed.b[grid.idx(i, j)].max(0.0);
            let (t, expected) = (fronts.arrival()[n], (ground + 0.3) / 0.2);
            if expected < 8.0 {
                assert!(
                    (t - expected).abs() < 0.1,
                    "ground {ground}: {t}, not {expected}"
                );
            } else {
                assert!(t.is_nan(), "ground {ground}: {t}");
            }
        }
    }
}
