//! Wave pools: one wave at a time over a floor somebody designed, and what a surfer gets from it.

mod design;
mod export;
mod floor;
mod handoff;
mod measure;
pub mod metrics;
mod run;
pub mod spec;

pub use design::{
    Aim, DESIGN_FORMAT, Design, Designed, Knob, Minimum, Score, Tried, Vary, design, nelder_mead,
    score, start_angle, start_delay,
};
pub use export::{ExportOptions, Exported, export};
pub use floor::PoolBed;
pub use handoff::{BEFORE_FOOT, Cut, Section, SectionOptions, section};
pub use measure::{measure, run_pool_spec};
pub use run::{PoolOptions, PoolSummary, estimate_pool, run_pool};
pub use spec::PoolSpec;
use wavecore::Breaking;

/// The slope of a front that counts as breaking, the tangent of 30 degrees: the onset the hybrid
/// breaking models this follows use (Tissier et al. 2012), and where the switch reads 0.8.
pub const STEEP: f64 = 0.577;

/// The breaking switch for a pool: by the front's slope alone.
///
/// The default also switches on where the surface stands 0.30 of the depth above still water. On a
/// pool's steep floor a wave passes that on the ramp, 8 to 11 m before it breaks. Here that
/// criterion is moved up to where only the film of a run-up on land meets it.
pub fn breaking() -> Breaking {
    Breaking {
        eta_ratio: (5.0, 6.0),
        ..Breaking::default()
    }
}
