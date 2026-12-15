//! `waveio`: the file formats around `wavecore`.
//!
//! A *bed file* is what the fetch tool writes and the solver reads; a *run* is what
//! the solver writes and a viewer reads; a *slice* is one wave breaking side-on, from the slice
//! solver, for the viewer's side view. All are a small JSON header next to raw
//! little-endian data, `f32` except in a run packed for export, specified in `docs/data-format.md`.

mod bed;
mod error;
mod run;
mod slice;

pub use bed::{BED_FORMAT, Bed, BedHeader, Frame, averaged};
pub use error::Error;
pub use run::{Encoding, RUN_FORMAT, Run, RunHeader, RunWriter, Stats, remove_run};
pub use slice::{Curl, Landing, SLICE_FORMAT, Slice, SliceHeader, SliceWriter};
