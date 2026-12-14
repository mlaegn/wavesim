//! The ocean: a swell from offshore over a real coast, where and how it breaks, and one of its
//! waves handed to a slice.

mod breaks;
mod handoff;
pub mod line;
mod plan;
mod swell;

pub use breaks::{
    BreakLine, BreakPoint, Breaker, FirstHarmonic, NEAR_PEAK, break_line, break_points, reflection,
    surf_similarity, update_breaks,
};
pub use handoff::HandoffLine;
pub use plan::{
    BREAKS_SHOWN, CELLS_PER_WAVELENGTH, FINE_DEPTH_PER_HEIGHT, Fine, Layout, MAX_SECOND_HARMONIC,
    Plan, RAMP_PERIODS, RunOptions, SETTLE_PERIODS, estimate_seconds, layout, plan,
    second_harmonic,
};
pub use swell::{MAX_UNSETTLED, Progress, Summary, run};
