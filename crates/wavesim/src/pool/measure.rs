//! A pool's break line measured from a run's frames (`wavesim pool measure`): the measures a pool
//! run takes at every step, taken instead from the surface it wrote. Another model's run, written
//! out as a wavesim run on the same grid, is measured exactly as wavesim's own is.
//!
//! Frames are far apart next to a solver's steps, so a front's arrival and steepness are placed
//! between frames as [`Fronts`] places them between steps: frames 0.05 s apart or closer are needed
//! for a peel speed.

use std::path::Path;

use wavecore::{Bathymetry, State};
use waveio::{Bed, Run};

use super::metrics::{Passage, Report, metrics};
use super::spec::PoolSpec;
use crate::front::Fronts;
use crate::{Error, setup};

/// The pool a run was made of, as its header keeps it in `waves.pool_spec`.
pub fn run_pool_spec(run: &waveio::RunHeader) -> Option<PoolSpec> {
    serde_json::from_value(run.waves.get("pool_spec")?.clone()).ok()
}

/// Measure the run in `dir` as a pool run of `spec` is measured: where its wave breaks on every row,
/// how fast that runs along the reef, and the rides. Its frames must have `eta`.
///
/// `steep` is the front slope that counts as breaking; a pool run's own is [`STEEP`](super::STEEP), 30 degrees.
/// Another model may need less: one whose breaking spreads a bore's front over several cells never
/// stands it as steep as wavesim's, whose bore is a cell or two wide.
pub fn measure(dir: &Path, spec: &PoolSpec, steep: f64) -> Result<Report, Error> {
    if !(steep > 0.0 && steep.is_finite()) {
        return Err(setup(format!(
            "a front slope of {steep}: it must be above 0"
        )));
    }
    let run = Run::read(dir)?;
    let h = &run.header;
    let cells = h.nx * h.ny;
    let mut bed = Bed {
        header: Bed::header_for(&h.name, h.nx, h.ny, h.dx, h.dy),
        elevation: run.header.read_bed(dir)?,
    };
    bed.header.description = String::from("the bed of a run, for measuring it");
    let grid = bed.grid();
    if (h.dx - spec.cell_m).abs() > 1e-9
        || cells != spec.cells(spec.length_m) * spec.cells(spec.width_m)
    {
        return Err(setup(format!(
            "{}: a grid of {} x {} cells of {} m, not the pool's {} x {} of {} m",
            dir.display(),
            h.nx,
            h.ny,
            h.dx,
            spec.cells(spec.length_m),
            spec.cells(spec.width_m),
            spec.cell_m
        )));
    }
    let bathymetry: Bathymetry = bed.bathymetry(0.0);
    let mut fronts = Fronts::new(grid, 0.5 * spec.wave.height_m, steep);
    let mut state = State::lake_at_rest(&grid, &bathymetry, 0.0);
    for k in 0..h.frame_count {
        let eta = run.frame(k);
        for (n, (i, j)) in grid.interior().enumerate() {
            let c = grid.idx(i, j);
            state.h[c] = (f64::from(eta[n]) - bathymetry.b[c]).max(0.0);
        }
        state.time = h.times[k];
        fronts.record(&bathymetry, &state);
    }
    let set = spec.settings();
    let found = metrics(
        &Passage {
            grid,
            bed: &bed.elevation,
            arrival: fronts.arrival(),
            steep: fronts.steep(),
            crest: fronts.crest(),
        },
        &set,
    );
    Ok(Report::new(set, found, None, None))
}
