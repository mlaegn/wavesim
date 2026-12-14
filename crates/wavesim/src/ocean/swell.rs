//! Run a monochromatic swell over a bed file and write frames.
//!
//! The swell travels along +x of the bed's frame (towards the beach), so the direction is chosen
//! when the bed is fetched. Where its wave-maker goes is for [`mod@super::plan`] to say. The sides are walls:
//! for a swell travelling along +x a wall is a mirror, so it leaves the incoming swell untouched.

use std::path::PathBuf;
use std::time::Instant;

use wavecore::{DispersionStats, GHOST, Relaxation, Solver, Sponge, State, WaveMaker};
use waveio::Bed;

use super::breaks::{FirstHarmonic, break_points};
use super::handoff::Catch;
use super::plan::{
    BREAKS_SHOWN, Fine, Layout, RAMP_PERIODS, RunOptions, SIGMA_CELLS, SPONGE_STRENGTH, beds,
    estimate_seconds, layout, model, solver_for,
};
use crate::Error;
use crate::run::{Stage, Times, f32s};

/// A run warns if, in the middle half of its width, the per-wave height of the cells in the sea
/// changed by more than this fraction per period over the waves its statistics recorded (the
/// median over those cells).
pub const MAX_UNSETTLED: f64 = 0.03;

pub struct Progress {
    pub time: f64,
    pub duration: f64,
    pub steps: u64,
    pub frames: usize,
    /// Highest water surface above still water among wet cells, in metres.
    pub max_rise: f64,
}

#[derive(Debug)]
pub struct Summary {
    /// Steps of both grids together.
    pub steps: u64,
    /// Steps and wall-clock seconds of the coarse grid, and of the fine one in a nested run.
    pub coarse_steps: u64,
    pub coarse_seconds: f64,
    pub fine_steps: u64,
    pub fine_seconds: f64,
    pub frames: usize,
    pub wall_seconds: f64,
    pub max_rise: f64,
    /// The run's header; for a nested run, the fine run's.
    pub header: PathBuf,
    /// The coarse run's header in a nested run.
    pub coarse_header: Option<PathBuf>,
    pub layout: Layout,
    /// How hard the dispersive solves worked, or `None` for shallow water.
    pub dispersion: Option<DispersionStats>,
    /// The run hit its wall-clock limit before reaching `duration`; the frames written so
    /// far are a valid, shorter run.
    pub truncated: bool,
    /// Things the run noticed that make its answer less trustworthy.
    pub warnings: Vec<String>,
}

/// What a swell run records beside the shared statistics, over the same steps (the last
/// [`BREAKS_SHOWN`] periods): the height of each wave, and the swell's first harmonic.
struct Waves {
    /// Crest to trough of each wave, period by period: a slow change of the mean level over
    /// the window, which the overall range takes in, does not get into these.
    period: f64,
    next_wave: f64,
    wave_max: Vec<f64>,
    wave_min: Vec<f64>,
    waves: Vec<Vec<f64>>,
    /// The swell's first harmonic, for how much of it the shore sends back.
    harmonic: FirstHarmonic,
}

impl Waves {
    fn new(period: f64, from: f64, cells: usize) -> Self {
        Self {
            period,
            next_wave: from + period,
            wave_max: vec![f64::NEG_INFINITY; cells],
            wave_min: vec![f64::INFINITY; cells],
            waves: Vec::new(),
            harmonic: FirstHarmonic::new(period, cells),
        }
    }

    /// Take in the surface `eta` at `time`, which stands for `seconds` of the statistics.
    fn record(&mut self, time: f64, seconds: f64, eta: &[f64]) {
        if time > self.next_wave + 1e-9 {
            self.close_wave();
        }
        let weights = self.harmonic.weights(time, seconds);
        for (n, &eta) in eta.iter().enumerate() {
            self.harmonic.add(n, eta, weights);
            self.wave_max[n] = self.wave_max[n].max(eta);
            self.wave_min[n] = self.wave_min[n].min(eta);
        }
    }

    /// End the wave in progress: its crest to trough, per cell, joins the record.
    fn close_wave(&mut self) {
        let heights = self
            .wave_max
            .iter()
            .zip(&self.wave_min)
            .map(|(hi, lo)| if hi.is_finite() { hi - lo } else { 0.0 })
            .collect();
        self.waves.push(heights);
        self.wave_max.fill(f64::NEG_INFINITY);
        self.wave_min.fill(f64::INFINITY);
        self.next_wave += self.period;
    }

    /// The mean crest-to-trough height of the waves recorded, per cell, or `None` before one
    /// whole wave has passed.
    fn wave_height(&self) -> Option<Vec<f64>> {
        let waves = &self.waves;
        let first = waves.first()?;
        Some(
            (0..first.len())
                .map(|n| waves.iter().map(|w| w[n]).sum::<f64>() / waves.len() as f64)
                .collect(),
        )
    }

    /// How much the per-wave height still changed from the first wave recorded to the last, per
    /// period: the median over the cells of the middle half of the width with at least 0.3 m of
    /// wave, or `None` with fewer than two waves.
    fn unsettled(&self, g: &wavecore::Grid) -> Option<f64> {
        let waves = &self.waves;
        if waves.len() < 2 {
            return None;
        }
        let (first, last) = (&waves[0], &waves[waves.len() - 1]);
        let mut change: Vec<f64> = (g.ny / 4..g.ny - g.ny / 4)
            .flat_map(|j| (0..g.nx).map(move |i| j * g.nx + i))
            .filter(|&n| first[n] > 0.3)
            .map(|n| (last[n] / first[n] - 1.0).abs() / (waves.len() - 1) as f64)
            .collect();
        if change.is_empty() {
            return None;
        }
        change.sort_by(f64::total_cmp);
        Some(change[change.len() / 2])
    }
}

/// One grid of a swell run: the shared [`Stage`], and what only a swell records.
struct SwellStage {
    stage: Stage,
    waves: Waves,
}

impl SwellStage {
    fn new(
        bed: Bed,
        solver: Solver,
        out: &std::path::Path,
        settings: serde_json::Value,
        times: Times,
        opts: &RunOptions,
    ) -> Result<Self, Error> {
        let stage = Stage::new(bed, solver, out, settings, opts.tide, times)?;
        let waves = Waves::new(opts.period, stage.stats.from, stage.stats.eta.len());
        Ok(Self { stage, waves })
    }

    /// Record a step of `dt` that has just ended (for the fine grid, after its relaxation zone
    /// has pulled it towards the coarse run).
    fn record(&mut self, dt: f64) {
        let seconds = self.stage.record(dt);
        self.record_waves(seconds);
    }

    /// One step, as long as is stable and no further than `until`, recorded.
    fn step(&mut self, until: f64) -> Result<(), Error> {
        let seconds = self.stage.step(until)?;
        self.record_waves(seconds);
        Ok(())
    }

    fn record_waves(&mut self, seconds: f64) {
        if seconds > 0.0 {
            let stage = &self.stage;
            self.waves.record(stage.time(), seconds, &stage.stats.eta);
        }
    }

    /// Write the statistics, the break line from column `break_from` on, and the header.
    /// Returns the header's path and [`Waves::unsettled`].
    fn finish(
        self,
        truncated: bool,
        mut notes: Vec<(&str, serde_json::Value)>,
        break_from: usize,
    ) -> Result<(PathBuf, Option<f64>), Error> {
        let Self { stage, mut waves } = self;
        if stage.time() >= waves.next_wave - 1e-9 {
            waves.close_wave();
        }
        let g = stage.bed.grid();
        let unsettled = waves.unsettled(&g);
        let mut extra = Vec::new();
        if let Some(height) = waves.wave_height() {
            let harmonic = waves.harmonic.amplitudes();
            let points = break_points(
                &height,
                &stage.bed.elevation,
                g.nx,
                g.ny,
                g.dx,
                break_from,
                stage.tide,
                waves.period,
                harmonic.as_deref(),
            );
            notes.push(("break_line", serde_json::json!(points)));
            notes.push(("waves_recorded", serde_json::json!(waves.waves.len())));
            if let Some(u) = unsettled {
                notes.push(("unsettled_per_period", serde_json::json!(u)));
            }
            extra.push(("wave_height", f32s(&height)));
            if let Some(harmonic) = harmonic {
                let (re, im) = harmonic.iter().map(|&(a, b)| (a as f32, b as f32)).unzip();
                extra.extend([("harmonic_re", re), ("harmonic_im", im)]);
            }
        }
        Ok((stage.finish(truncated, &notes, &extra)?, unsettled))
    }
}

/// Surface elevation and velocity `(eta, u, v)` that a cell of a relaxation zone is pulled
/// towards.
type Target = (f64, f64, f64);

/// The coarse run's surface and velocity at each cell of the fine grid's relaxation zones,
/// interpolated bilinearly from the wet coarse cells around it (dry ones would put the bed's
/// height in as the surface), or no water where none of them is wet.
struct Sampler {
    /// Per zone cell: four padded coarse indices and their weights.
    corners: Vec<[(usize, f64); 4]>,
}

impl Sampler {
    fn new(zone: &Relaxation, fine: &Bed, f: &Fine, coarse: &Bed, crop: usize) -> Self {
        let (cg, fg) = (coarse.grid(), fine.grid());
        let corners = zone
            .cells()
            .map(|(i, j)| {
                // Centre of the fine cell in the bed file's frame, then in coarse cells.
                let x = (f.x0 + i - GHOST) as f64 * fg.dx + 0.5 * fg.dx;
                let y = (j - GHOST) as f64 * fg.dy + 0.5 * fg.dy;
                let cx = x / cg.dx - crop as f64 - 0.5;
                let cy = y / cg.dy - 0.5;
                let (ix, iy) = (cx.floor(), cy.floor());
                let (wx, wy) = (cx - ix, cy - iy);
                let at = |di: f64, dj: f64| {
                    let pi = ((ix + di) as isize + GHOST as isize)
                        .clamp(GHOST as isize - 1, (cg.nx + GHOST) as isize)
                        as usize;
                    let pj = ((iy + dj) as isize + GHOST as isize)
                        .clamp(GHOST as isize - 1, (cg.ny + GHOST) as isize)
                        as usize;
                    cg.idx(pi, pj)
                };
                [
                    (at(0.0, 0.0), (1.0 - wx) * (1.0 - wy)),
                    (at(1.0, 0.0), wx * (1.0 - wy)),
                    (at(0.0, 1.0), (1.0 - wx) * wy),
                    (at(1.0, 1.0), wx * wy),
                ]
            })
            .collect();
        Self { corners }
    }

    /// `(eta, u, v)` per zone cell from the coarse water `s` over the coarse bed `b`, whose
    /// ghost cells must be filled.
    fn sample(&self, s: &State, b: &[f64]) -> Vec<Target> {
        self.corners
            .iter()
            .map(|corners| {
                let (mut eta, mut u, mut v, mut weight) = (0.0, 0.0, 0.0, 0.0);
                for &(k, w) in corners {
                    if s.h[k] > 1e-3 && w > 0.0 {
                        eta += w * (s.h[k] + b[k]);
                        u += w * s.hu[k] / s.h[k];
                        v += w * s.hv[k] / s.h[k];
                        weight += w;
                    }
                }
                if weight > 0.0 {
                    (eta / weight, u / weight, v / weight)
                } else {
                    (f64::NEG_INFINITY, 0.0, 0.0)
                }
            })
            .collect()
    }
}

/// How far the run has got: the coarse grid's time, and the main run's frames.
fn progress(coarse: &SwellStage, fine: Option<&SwellStage>, duration: f64) -> Progress {
    let coarse = &coarse.stage;
    let fine = fine.map(|f| &f.stage);
    let main = fine.unwrap_or(coarse);
    Progress {
        time: coarse.time(),
        duration,
        steps: coarse.steps + fine.map_or(0, |f| f.steps),
        frames: main.frames,
        max_rise: main.max_rise,
    }
}

/// Remove what an earlier run left in `out` that a new one might not write over: its hand-off
/// lines and, from a nested run, the coarse run. Otherwise a run that saves no line, or runs on
/// one grid, leaves the old run's line for a slice to take and the old coarse run for the spot
/// sheet's travel times, as if they were its own. Files wavesim did not write are kept; the run's
/// own files are cleared when it opens them ([`waveio::RunWriter::create`]).
fn clear_previous(out: &std::path::Path) -> Result<(), Error> {
    let io = |path: &std::path::Path| {
        let path = path.to_path_buf();
        move |source| waveio::Error::Io { path, source }
    };
    let coarse = out.join("coarse");
    waveio::remove_run(&coarse)?;
    // Only goes if nothing else is in it.
    let _ = std::fs::remove_dir(&coarse);
    let entries = match std::fs::read_dir(out) {
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(()),
        entries => entries.map_err(io(out))?,
    };
    for entry in entries {
        let path = entry.map_err(io(out))?.path();
        let name = path.file_name().and_then(|n| n.to_str()).unwrap_or("");
        if name.starts_with("handoff_y") && name.ends_with(".json") && path.is_file() {
            std::fs::remove_file(&path).map_err(io(&path))?;
        }
    }
    Ok(())
}

/// Run the simulation and write the run directory (and, for a nested run, the coarse run in
/// its `coarse` subdirectory). `on_progress` is called after every frame of the main run. An
/// earlier run in the same directory is replaced: its files are removed before the first frame,
/// so a run that stops part-way leaves no `run.json` rather than the old one, and nothing of the
/// old run survives to be read as this one's. Other files in the directory are kept.
pub fn run(opts: &RunOptions, mut on_progress: impl FnMut(&Progress)) -> Result<Summary, Error> {
    let started = Instant::now();
    let full = Bed::read(&opts.bed)?;
    let layout = layout(&full, opts)?;
    let estimate = estimate_seconds(&full, opts, &layout);
    if let Some(budget) = opts.budget_seconds
        && estimate > budget
    {
        return Err(Error::OverBudget {
            estimate,
            budget,
            threads: opts.threads,
            background: opts.background,
        });
    }
    let plan = layout.coarse;
    let (coarse_bed, fine_bed) = beds(&full, &layout);
    // The hand-off points, checked before anything is written.
    let mut catches = opts
        .handoff
        .iter()
        .map(|&line| match (&layout.fine, &fine_bed) {
            (Some(f), Some(bed)) => Catch::new(
                bed,
                opts.tide,
                line,
                f.x0 as f64 * bed.header.dx,
                (opts.height, opts.period),
                &opts.out,
            ),
            _ => Catch::new(
                &coarse_bed,
                opts.tide,
                line,
                plan.crop as f64 * coarse_bed.header.dx,
                (opts.height, opts.period),
                &opts.out,
            ),
        })
        .collect::<Result<Vec<_>, _>>()?;
    let grid = coarse_bed.grid();
    let maker_x = plan.maker_x - plan.crop as f64 * grid.dx;
    let maker = WaveMaker {
        x: maker_x,
        amplitude: opts.height / 2.0,
        period: opts.period,
        angle: 0.0,
        sigma: SIGMA_CELLS * grid.dx,
        ramp_periods: RAMP_PERIODS,
    };
    let solver = solver_for(&coarse_bed, plan.crop as f64 * coarse_bed.header.dx, opts)
        .with_wavemaker(maker)
        .with_sponge(
            Sponge::new(plan.sponge_offshore, SPONGE_STRENGTH).edges(true, false, false, false),
        );
    let settings = serde_json::json!({
        "wave_height_m": opts.height,
        "wave_period_s": opts.period,
        "tide_m": opts.tide,
        "duration_s": plan.duration,
        "frame_interval_s": opts.frame_interval,
        "maker_x_m": maker_x,
        "cropped_offshore_m": plan.crop as f64 * grid.dx,
        "maker_sigma_m": SIGMA_CELLS * grid.dx,
        // Where the wave-maker's own bump has died away. Seaward of this the surface is the
        // source and the sponge, not sea, so a viewer should start here.
        "near_field_end_m": maker_x + 6.0 * SIGMA_CELLS * grid.dx,
        "maker_depth_m": plan.maker_depth,
        "maker_depth_min_m": plan.maker_depth_min,
        "maker_second_harmonic": plan.second_harmonic,
        "sponge_offshore_cells": plan.sponge_offshore,
        // The sides are walls, which mirror the bed: on the Pipeline bed the middle half of the
        // width was right to within 4% against a domain nearly twice as wide, so a viewer
        // should show that and trim this many rows on each side.
        "side_margin_cells": grid.ny / 4,
        "manning": opts.manning,
        "direction": "along +x of the bed frame",
        "model": model(opts),
        "dispersive": opts.dispersive,
        "breaking_viscosity": opts.breaking_viscosity,
        "shallow_inside_from": opts.shallow_inside.as_ref().map(|l| l.from.display().to_string()),
    });
    let coarse_out = match layout.fine {
        Some(_) => opts.out.join("coarse"),
        None => opts.out.clone(),
    };
    let stats_from = plan.duration - BREAKS_SHOWN * opts.period;
    clear_previous(&opts.out)?;
    let times = |start: f64| Times {
        start,
        stats_from,
        frame_interval: opts.frame_interval,
    };
    let mut coarse = SwellStage::new(coarse_bed, solver, &coarse_out, settings, times(0.0), opts)?;

    // The fine grid, its relaxation zones, and the coarse water they are pulled towards.
    let mut nest = match (layout.fine, fine_bed) {
        (Some(f), Some(bed)) => {
            let fg = bed.grid();
            let zone = Relaxation::new(
                &fg,
                &[Sponge::new(f.zone_offshore, SPONGE_STRENGTH).edges(true, false, false, false)],
            );
            let sampler = Sampler::new(&zone, &bed, &f, &coarse.stage.bed, plan.crop);
            let settings = serde_json::json!({
                    "wave_height_m": opts.height,
                    "wave_period_s": opts.period,
                    "tide_m": opts.tide,
                    "duration_s": plan.duration,
                    "frame_interval_s": opts.frame_interval,
                    "cropped_offshore_m": f.x0 as f64 * fg.dx,
                    "side_margin_cells": fg.ny / 4,
                    "nested_in": "coarse",
                    "coarse_cell_m": coarse.stage.bed.header.dx,
                    "fine_start_s": f.start,
                    "edge_depth_m": f.edge_depth,
                    "zone_offshore_cells": f.zone_offshore,
                    // The relaxation zone is the coarse run, not this one: a viewer should start
                    // past it.
                    "near_field_end_m": f.zone_offshore as f64 * fg.dx,
                    "sponge_offshore_cells": f.zone_offshore,
                    "manning": opts.manning,
                    "direction": "along +x of the bed frame",
                    "model": model(opts),
                    "dispersive": opts.dispersive,
                    "breaking_viscosity": opts.breaking_viscosity,
            "shallow_inside_from": opts.shallow_inside.as_ref().map(|l| l.from.display().to_string()),
                });
            let solver = solver_for(&bed, f.x0 as f64 * fg.dx, opts);
            let stage = SwellStage::new(bed, solver, &opts.out, settings, times(f.start), opts)?;
            Some((stage, zone, sampler, f))
        }
        _ => None,
    };

    let mut truncated = false;
    let mut fine_seconds = 0.0;
    // Columns of the coarse grid under the fine grid's offshore relaxation zone.
    let zone_columns = layout.fine.map(|f| {
        let ratio = full.header.dx / coarse.stage.bed.header.dx;
        let first = (f.x0 as f64 * ratio) as usize - plan.crop;
        let last = ((f.x0 + f.zone_offshore) as f64 * ratio).ceil() as usize - plan.crop;
        (first, last.min(coarse.stage.bed.header.nx))
    });
    // The coarse water just before its latest step, and the zone's targets sampled at both ends
    // of that step.
    let mut before: Option<State> = None;
    let mut targets: Option<(f64, Vec<Target>, f64, Vec<Target>)> = None;
    loop {
        if opts
            .max_wall_seconds
            .is_some_and(|limit| started.elapsed().as_secs_f64() > limit)
        {
            truncated = true;
            break;
        }
        let fine_active = nest
            .as_ref()
            .is_some_and(|(_, _, _, f)| coarse.stage.time() >= f.start - 1e-9);
        if !fine_active {
            if coarse.stage.frame_if_due()? {
                on_progress(&progress(
                    &coarse,
                    nest.as_ref().map(|n| &n.0),
                    plan.duration,
                ));
            }
            if coarse.stage.time() >= plan.duration - 1e-9 {
                break;
            }
            before = Some(coarse.stage.state.clone());
            coarse.step(plan.duration)?;
            if nest.is_none() {
                for c in &mut catches {
                    c.check(&coarse.stage, stats_from)?;
                }
            }
            continue;
        }
        let Some((fine, zone, sampler, _)) = nest.as_mut() else {
            unreachable!("the fine grid is active only in a nested run")
        };
        fine.stage.frame_if_due()?;
        if fine.stage.time() >= plan.duration - 1e-9 {
            coarse.stage.frame_if_due()?;
            break;
        }
        // The fine grid's own step, with the coarse run ahead of it to bracket its end.
        let dt = fine.stage.next_dt(plan.duration)?;
        let end = fine.stage.time() + dt;
        while coarse.stage.time() < end - 1e-9 {
            if coarse.stage.frame_if_due()? {
                on_progress(&progress(&coarse, Some(fine), plan.duration));
            }
            before = Some(coarse.stage.state.clone());
            coarse.step(plan.duration)?;
            targets = None;
        }
        let fine_started = Instant::now();
        if targets.is_none() {
            let cg = coarse.stage.bed.grid();
            let mut then = before.clone().expect("the coarse run has stepped");
            let mut now = coarse.stage.state.clone();
            then.fill_boundaries(&cg, false);
            now.fill_boundaries(&cg, false);
            let b = &coarse.stage.solver.bed.b;
            targets = Some((
                then.time,
                sampler.sample(&then, b),
                now.time,
                sampler.sample(&now, b),
            ));
        }
        let (t0, from, t1, to) = targets.as_ref().expect("sampled above");
        let w = ((end - t0) / (t1 - t0)).clamp(0.0, 1.0);
        let lerp = |m: usize| {
            let (a, c) = (from[m], to[m]);
            if a.0.is_finite() && c.0.is_finite() {
                (
                    a.0 + w * (c.0 - a.0),
                    a.1 + w * (c.1 - a.1),
                    a.2 + w * (c.2 - a.2),
                )
            } else if w < 0.5 {
                a
            } else {
                c
            }
        };
        fine.stage.advance(dt);
        let fg = fine.stage.bed.grid();
        zone.apply(&fg, &fine.stage.solver.bed, &mut fine.stage.state, dt, lerp);
        fine.record(dt);
        for c in &mut catches {
            c.check(&fine.stage, stats_from)?;
        }
        fine_seconds += fine_started.elapsed().as_secs_f64();
    }

    // The coarse run must not break where it drives the fine one: under the fine grid's
    // offshore zone, in the middle half of the width, which is the part worth looking at.
    let breaking_in_zone = zone_columns.map_or(0.0, |(first, last)| {
        let (g, fraction) = (coarse.stage.bed.grid(), coarse.stage.breaking_fraction());
        (g.ny / 4..g.ny - g.ny / 4)
            .flat_map(|j| fraction[j * g.nx + first..j * g.nx + last].to_vec())
            .fold(0.0, f64::max)
    });
    // The coarse grid's break line starts past its wave-maker's own bump; the fine grid's past
    // its relaxation zone, which is the coarse run. So do the hand-off lines' checks.
    let past_maker = ((maker_x + 6.0 * SIGMA_CELLS * grid.dx) / grid.dx).ceil() as usize;
    let mut warnings = Vec::new();
    for c in &catches {
        let (stage, from) = match &nest {
            Some((fine, _, _, f)) => (&fine.stage, f.zone_offshore),
            None => (&coarse.stage, past_maker),
        };
        warnings.extend(c.finish(stage, from)?);
    }
    for c in catches.iter().filter(|c| c.doc.is_none()) {
        warnings.push(format!(
            "no crest passed the hand-off point on y = {} m once the sea had settled, so nothing \
             was saved for the slice solver",
            c.line.y
        ));
    }
    if breaking_in_zone > 0.0 {
        warnings.push(format!(
            "the coarse run broke inside the fine grid's offshore relaxation zone {:.0}% of the \
             time at worst, in the middle half of the width: the fine grid should start in deeper \
             water",
            100.0 * breaking_in_zone
        ));
    }
    let coarse_steps = coarse.stage.steps;
    let coarse_dispersion = coarse.stage.solver.dispersion_stats();
    let (main_out, coarse_header) = match nest {
        Some((fine, _, _, f)) => {
            let (coarse_header, _) = coarse.finish(truncated, Vec::new(), past_maker)?;
            let (steps, frames, max_rise) =
                (fine.stage.steps, fine.stage.frames, fine.stage.max_rise);
            let dispersion = fine.stage.solver.dispersion_stats();
            let notes = vec![(
                "coarse_breaking_in_zone",
                serde_json::json!(breaking_in_zone),
            )];
            let (header, unsettled) = fine.finish(truncated, notes, f.zone_offshore)?;
            (
                (header, steps, frames, max_rise, dispersion, unsettled),
                Some(coarse_header),
            )
        }
        None => {
            let (frames, max_rise) = (coarse.stage.frames, coarse.stage.max_rise);
            let (header, unsettled) = coarse.finish(truncated, Vec::new(), past_maker)?;
            (
                (header, 0, frames, max_rise, coarse_dispersion, unsettled),
                None,
            )
        }
    };
    let (header, fine_steps, frames, max_rise, dispersion, unsettled) = main_out;
    if let Some(u) = unsettled.filter(|&u| u > MAX_UNSETTLED) {
        warnings.push(format!(
            "the waves had not settled: their height still changed by {:.0}% per period over the \
             waves recorded (the median over the middle half); run longer with --duration",
            100.0 * u
        ));
    }
    let wall_seconds = started.elapsed().as_secs_f64();
    Ok(Summary {
        steps: coarse_steps + fine_steps,
        coarse_steps,
        coarse_seconds: wall_seconds - fine_seconds,
        fine_steps,
        fine_seconds,
        frames,
        wall_seconds,
        max_rise,
        header,
        coarse_header,
        layout,
        dispersion,
        truncated,
        warnings,
    })
}
