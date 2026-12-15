//! `wavesim pool`: send one wave down a pool, watch it break and the water calm down again, and
//! write it all as a run, with what the wave gives its surfers in the header's `pool` block.

use std::path::PathBuf;
use std::time::Instant;

use wavecore::{Bathymetry, Dispersion, Grid, Order, Solver, State};

use super::metrics::{Passage, Report, Stillness, metrics, reset_time};
use super::spec::PoolSpec;
use super::{STEEP, breaking};
use crate::front::Fronts;
use crate::run::{Stage, Times, f32s, wall_seconds};
use crate::{Error, human, setup};

/// How often the pool is checked for calm, s.
const LOOK_EVERY: f64 = 0.25;

/// A pool that has been calm this long is taken to stay calm, s.
const STAYS_CALM: f64 = 10.0;

#[derive(Clone, Debug)]
pub struct PoolOptions {
    pub out: PathBuf,
    /// Only for the time estimate, as for `wavesim run`.
    pub threads: usize,
    pub background: bool,
    /// Refuse a run estimated to take longer than this, and stop one that does, keeping what it
    /// has.
    pub max_wall_seconds: Option<f64>,
}

/// What a finished pool run found.
#[derive(Clone, Debug)]
pub struct PoolSummary {
    pub header: PathBuf,
    pub report: Report,
    pub frames: usize,
    pub steps: u64,
    /// Simulated, and on the clock.
    pub seconds: f64,
    pub wall_seconds: f64,
    /// The water the pool gained by the end, m^3: what the modules pushed in, less what a beach took
    /// out again.
    pub gained_m3: f64,
    pub truncated: bool,
}

/// The solver every pool wave runs on.
fn solver(grid: Grid, bed: Bathymetry) -> Solver {
    Solver::new(grid, bed)
        .with_order(Order::Fifth)
        .with_dispersion(Dispersion {
            breaking: breaking(),
            ..Dispersion::default()
        })
}

/// The pool's floor, and the solver its wave runs on: its modules, and its beach if it has one.
/// A section ([`super::handoff`]) runs the same pool again up to its hand-off.
pub(super) fn pool_solver(spec: &PoolSpec) -> (waveio::Bed, Solver) {
    let bed = spec.bed();
    let mut pool = solver(bed.grid(), bed.bathymetry(0.0)).with_flux_sources(spec.sources());
    if let Some(sponge) = spec.sponge() {
        pool = pool.with_sponge(sponge);
    }
    (bed, pool)
}

/// The tank one wave's energy is read in: the same modules at the end of a flat floor, long enough
/// that the wave has not met the far wall when the last of them stops. Modules fired together make
/// the same wave on every row, so a few rows stand for the whole width.
fn tank(spec: &PoolSpec) -> (Grid, f64) {
    let room = spec.speed() * (spec.last_push() - spec.peak()) + 10.0 * spec.depth_m;
    let (ny, share) = match spec.cells(spec.width_m) {
        all if spec.modules.delay_s == 0.0 => (4, all as f64 / 4.0),
        all => (all, 1.0),
    };
    let dx = spec.cell_m;
    (Grid::new((room / dx).ceil() as usize, ny, dx, dx), share)
}

/// The water's energy in one wave, J, before anything has broken.
fn wave_energy(spec: &PoolSpec) -> f64 {
    let (grid, share) = tank(spec);
    let bed = Bathymetry::flat(&grid, spec.depth_m);
    let solver = solver(grid, bed).with_flux_sources(spec.sources());
    let mut s = State::lake_at_rest(&grid, &solver.bed, 0.0);
    while s.time < spec.last_push() {
        let dt = solver.stable_dt(&s);
        solver.step(&mut s, dt);
    }
    share * solver.energy(&mut s, 0.0).total()
}

/// A rough guess of how long [`run_pool`] takes at most, in wall-clock seconds: it stops earlier if
/// the pool is calm earlier.
pub fn estimate_pool(spec: &PoolSpec, opts: &PoolOptions) -> f64 {
    let stage = |bed: &waveio::Bed, seconds: f64| {
        wall_seconds(bed, 0.0, seconds, true, opts.threads, opts.background)
    };
    let (g, _) = tank(spec);
    let tank = waveio::Bed {
        header: waveio::Bed::header_for("tank", g.nx, g.ny, g.dx, g.dy),
        elevation: vec![-spec.depth_m as f32; g.nx * g.ny],
    };
    stage(&spec.bed(), spec.max_duration_s) + stage(&tank, spec.last_push())
}

/// Run one wave down the pool and write the run. It stops once the pool has been calm for
/// ten seconds, or at the spec's longest duration. `on_progress` gets the simulated time
/// and the frames so far, after every frame.
pub fn run_pool(
    spec: &PoolSpec,
    opts: &PoolOptions,
    mut on_progress: impl FnMut(f64, usize),
) -> Result<PoolSummary, Error> {
    let started = Instant::now();
    spec.check()?;
    let estimate = estimate_pool(spec, opts);
    if let Some(limit) = opts.max_wall_seconds
        && estimate > limit
    {
        return Err(setup(format!(
            "this pool could take about {}, more than its limit of {}; allow it with a larger \
             --max-minutes, or make it smaller (a larger --cell, or a shorter max_duration_s)",
            human(estimate),
            human(limit)
        )));
    }
    let energy = wave_energy(spec);

    let (bed, pool) = pool_solver(spec);
    let grid = bed.grid();
    let set = spec.settings();
    let settings = serde_json::json!({
        "wave_height_m": spec.wave.height_m,
        "tide_m": 0.0,
        "frame_interval_s": spec.frame_interval_s,
        "maker_x_m": 0.0,
        "near_field_end_m": set.from_x_m,
        // Walls the pool really has: nothing to trim.
        "side_margin_cells": 0,
        "direction": "along +x, from the modules to the beach",
        "model": "Serre-Green-Naghdi (flat-bed operator), breaking by the front's slope, \
                  fifth-order upwind-biased scheme",
        "dispersive": true,
        "pool_spec": spec,
    });
    let times = Times {
        start: 0.0,
        stats_from: 0.0,
        frame_interval: spec.frame_interval_s,
    };
    let mut stage = Stage::new(bed, pool, &opts.out, settings, 0.0, times)?;

    // Where the surfers wait and take off: over the reef's slope, between its foot and its shelf.
    let lineup: Vec<usize> = grid
        .interior()
        .filter(|&(i, j)| {
            let depth = -stage.solver.bed.b[grid.idx(i, j)];
            depth > spec.shelf() + 1e-3 && depth < spec.depth_m - 1e-3
        })
        .map(|(i, j)| grid.idx(i, j))
        .collect();
    let before = stage.state.volume(&grid);
    // Without a beach the water the modules pushed in stays, and calm is a little higher.
    let level = match spec.beach {
        Some(_) => 0.0,
        None => spec.pushed_volume() / (spec.length_m * spec.width_m),
    };

    let mut fronts = Fronts::new(grid, 0.5 * spec.wave.height_m, STEEP);
    fronts.record(&stage.solver.bed, &stage.state);
    let mut record: Vec<Stillness> = Vec::new();
    let mut next_look = spec.last_push();
    let mut truncated = false;
    loop {
        if stage.frame_if_due()? {
            on_progress(stage.time(), stage.frames);
        }
        if stage.time() >= next_look {
            let energy_j = stage.solver.energy(&mut stage.state, level).total();
            let s = &stage.state;
            let speed_ms = lineup
                .iter()
                .filter(|&&k| s.h[k] > 0.0)
                .map(|&k| s.hu[k].hypot(s.hv[k]) / s.h[k])
                .fold(0.0, f64::max);
            let t_s = stage.time();
            record.push(Stillness {
                t_s,
                energy_j,
                speed_ms,
            });
            next_look += LOOK_EVERY;
            if reset_time(&record, 0.0, energy).is_some_and(|calm| t_s - calm >= STAYS_CALM) {
                break;
            }
        }
        if stage.time() >= spec.max_duration_s - 1e-9 {
            break;
        }
        if opts
            .max_wall_seconds
            .is_some_and(|limit| started.elapsed().as_secs_f64() > limit)
        {
            truncated = true;
            break;
        }
        stage.step(spec.max_duration_s)?;
        fronts.record(&stage.solver.bed, &stage.state);
    }

    let found = metrics(
        &Passage {
            grid,
            bed: &stage.bed.elevation,
            arrival: fronts.arrival(),
            steep: fronts.steep(),
            crest: fronts.crest(),
        },
        &set,
    );
    // The next wave can follow this one by as long as the pool takes to calm down from the first
    // moment it broke: it needs the same time to get there.
    let broke = found
        .break_line
        .iter()
        .flatten()
        .map(|p| p.t_s)
        .min_by(f64::total_cmp);
    let reset = broke.and_then(|t| reset_time(&record, t, energy));
    let report = Report::new(set, found, Some(energy), reset);
    let block = serde_json::to_value(&report).map_err(|source| waveio::Error::Json {
        path: opts.out.join("run.json"),
        source,
    })?;
    stage.writer.pool(block);
    let (frames, steps, seconds) = (stage.frames, stage.steps, stage.time());
    let gained_m3 = stage.state.volume(&grid) - before;
    let extra = [
        ("arrival", f32s(fronts.arrival())),
        ("steep", f32s(fronts.steep())),
        ("crest", f32s(fronts.crest())),
    ];
    let header = stage.finish(truncated, &[], &extra)?;
    Ok(PoolSummary {
        header,
        report,
        frames,
        steps,
        seconds,
        wall_seconds: started.elapsed().as_secs_f64(),
        gained_m3,
        truncated,
    })
}
