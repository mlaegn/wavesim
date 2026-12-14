//! How much energy the water holds, as the equations count it.

use crate::bathymetry::Bathymetry;
use crate::dispersion::H_DISPERSION_MIN;
use crate::grid::Grid;
use crate::solver::{G, velocity};
use crate::state::State;

/// Density of fresh water in kg/m^3, which is what a pool holds. For the sea, scale an
/// [`Energy`] by 1.025.
pub const FRESH_WATER: f64 = 1000.0;

/// The energy of water in motion over what it would have at rest, in joules, for
/// [`FRESH_WATER`].
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Energy {
    /// Of the surface's shape: `rho g eta^2 / 2` per square metre of still water.
    pub potential: f64,
    /// Of the flow along the bed: `rho h |u|^2 / 2`.
    pub horizontal: f64,
    /// Of the water's rise and fall, which shallow water leaves out and the Serre-Green-Naghdi
    /// equations carry: `rho h^3 (div u)^2 / 6` over a flat bed.
    pub vertical: f64,
}

impl Energy {
    pub fn total(&self) -> f64 {
        self.potential + self.horizontal + self.vertical
    }
}

/// The energy of `s` over still water at `level`. `phi` is the dispersive terms' switch in every
/// padded cell, or `None` for shallow water: the rise and fall counts only as far as the
/// equations carry it, which where a wave breaks is not at all. Fill the ghost cells of `s` first.
pub(crate) fn energy(
    grid: &Grid,
    bed: &Bathymetry,
    s: &State,
    level: f64,
    phi: Option<&[f64]>,
) -> Energy {
    let w = grid.width();
    let (ix, iy) = (0.5 / grid.dx, 0.5 / grid.dy);
    // As in the dispersive terms, a film too thin for them takes no part.
    let flow = |k: usize, q: &[f64]| {
        if s.h[k] < H_DISPERSION_MIN {
            0.0
        } else {
            velocity(s.h[k], q[k])
        }
    };
    let mut sum = Energy::default();
    for (i, j) in grid.interior() {
        let k = grid.idx(i, j);
        let (h, b) = (s.h[k], bed.b[k] - level);
        // Lifting water from the still level to where it is. Where the bed is below that level the
        // still water is there to begin with; on land all of it has been carried up.
        let eta = h + b;
        sum.potential += 0.5 * G * (eta * eta - b.max(0.0).powi(2));
        sum.horizontal += 0.5 * h * (velocity(h, s.hu[k]).powi(2) + velocity(h, s.hv[k]).powi(2));
        if let Some(phi) = phi
            && h >= H_DISPERSION_MIN
        {
            let div = (flow(k + 1, &s.hu) - flow(k - 1, &s.hu)) * ix
                + (flow(k + w, &s.hv) - flow(k - w, &s.hv)) * iy;
            sum.vertical += phi[k] * h.powi(3) * div * div / 6.0;
        }
    }
    let scale = FRESH_WATER * grid.dx * grid.dy;
    Energy {
        potential: sum.potential * scale,
        horizontal: sum.horizontal * scale,
        vertical: sum.vertical * scale,
    }
}
