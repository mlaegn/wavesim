//! `wavecore`: pure-numerics nearshore wave solver.
//!
//! No file I/O, no graphics, no GDAL, and no threads unless the optional `parallel` feature
//! (rayon, row by row, with results byte-identical to the serial build) is turned on. That
//! keeps it compilable to WASM and portable to a GPU. Reading files and writing output belong
//! in other crates.
//!
//! ```
//! use wavecore::{Bathymetry, Grid, Solver, State};
//!
//! let grid = Grid::new(64, 48, 3.0, 3.0);
//! let bed = Bathymetry::plane_beach(&grid, 0.02, 8.0);
//! let mut state = State::lake_at_rest(&grid, &bed, 0.0);
//! let solver = Solver::new(grid, bed);
//!
//! let dt = solver.stable_dt(&state);
//! solver.step(&mut state, dt);
//! ```
//!
//! Generating waves: a wave-maker radiates a monochromatic wave into a channel, a sponge
//! layer absorbs what reaches the far end, and Manning friction is optional.
//!
//! ```
//! use wavecore::{Bathymetry, Grid, Solver, Sponge, State, WaveMaker};
//!
//! let grid = Grid::new(400, 4, 0.5, 0.5);
//! let bed = Bathymetry::flat(&grid, 2.0);
//! let maker = WaveMaker {
//!     x: 100.0,           // source line, metres
//!     amplitude: 0.05,    // metres
//!     period: 12.0,       // seconds
//!     angle: 0.0,         // radians from +x
//!     sigma: 2.0,         // source width, metres
//!     ramp_periods: 2.0,
//! };
//! let solver = Solver::new(grid, bed)
//!     .with_wavemaker(maker)
//!     .with_sponge(Sponge::new(60, 1.0).edges(true, true, false, false))
//!     .with_manning(0.02);
//! let mut state = State::lake_at_rest(&grid, &solver.bed, 0.0);
//!
//! let dt = solver.stable_dt(&state);
//! solver.step(&mut state, dt);
//! assert!(state.time > 0.0);
//! ```

pub mod bathymetry;
pub mod dispersion;
pub mod eddy;
pub mod energy;
pub mod flux;
pub mod forcing;
pub mod grid;
mod par;

/// Grids with fewer cells than this, counting the ghost layers, run on one thread whatever the
/// thread pool holds.
pub const THREADED_CELLS: usize = par::MIN_CELLS;
pub mod solver;
pub mod state;

pub use bathymetry::Bathymetry;
pub use dispersion::{Breaking, Dispersion, DispersionStats};
pub use eddy::EddyViscosity;
pub use energy::{Energy, FRESH_WATER};
pub use flux::{FluxHistory, FluxSource, KH_CUT, MAX_LOSS, SIGMA_DEPTHS, Stand};
pub use forcing::{LinearWave, Relaxation, Sponge, WaveMaker, linear_wave, manning_factor};
pub use grid::{GHOST, Grid};
pub use solver::{G, H_DRY, Limiting, Order, Solver};
pub use state::State;
