//! Runs of the wave model, read from a bed and written as frames.
//!
//! Two uses sit side by side on shared code: [`ocean`] runs a swell over a real coast, and
//! [`pool`] works out what one wave in a wave pool gives a surfer. They use the files here and
//! never each other; what both need moves here, and nothing here uses either of them
//! (`tests/layout.rs` checks it).

mod approach;
pub mod front;
pub mod ocean;
pub mod pool;
mod run;
pub mod slice;

pub use front::Fronts;
pub use ocean::{
    BREAKS_SHOWN, BreakLine, BreakPoint, Breaker, CELLS_PER_WAVELENGTH, FINE_DEPTH_PER_HEIGHT,
    Fine, FirstHarmonic, HandoffLine, Layout, MAX_SECOND_HARMONIC, MAX_UNSETTLED, NEAR_PEAK, Plan,
    Progress, RAMP_PERIODS, RunOptions, SETTLE_PERIODS, Summary, break_line, break_points,
    estimate_seconds, layout, plan, reflection, run, second_harmonic, surf_similarity,
    update_breaks,
};
pub use run::BREAKING;
pub use waveio::Bed;

#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error(transparent)]
    Io(#[from] waveio::Error),
    #[error("{0}")]
    Setup(String),
    #[error("the solution blew up at t = {time:.1} s ({what})")]
    Unstable { time: f64, what: String },
    #[error(
        "this run would take about {} on {threads} thread(s){}, more than its budget of {}; \
         allow it with a larger --max-minutes, or make it smaller (a coarser bed with \
         tools/fetch_spot.py --cell 6, or a shorter --duration)",
        human(*.estimate), if *.background { " on the efficiency cores" } else { "" }, human(*.budget)
    )]
    OverBudget {
        estimate: f64,
        budget: f64,
        threads: usize,
        background: bool,
    },
}

/// "45 seconds", "3.5 minutes".
pub fn human(seconds: f64) -> String {
    if seconds < 90.0 {
        format!("{seconds:.0} seconds")
    } else {
        format!("{:.1} minutes", seconds / 60.0)
    }
}

pub(crate) fn setup(msg: impl Into<String>) -> Error {
    Error::Setup(msg.into())
}
