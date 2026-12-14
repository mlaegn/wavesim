//! Planning a swell run: where the wave-maker and the sponge go, the two grids, how long to
//! simulate, and how long that takes.
//!
//! The wave-maker makes a sinusoid, so it goes in the shallowest water where a sinusoid is still
//! the right wave (see [`MAX_SECOND_HARMONIC`]); a sponge behind it absorbs the seaward-going
//! half, and the bed further offshore than the sponge needs is cropped off.

use std::path::PathBuf;

use wavecore::{Dispersion, EddyViscosity, G, GHOST, Order, Solver, linear_wave};
use waveio::Bed;

use super::breaks::BreakLine;
use super::handoff::{HandoffLine, handoff_point, handoff_reach};
use crate::run::wall_seconds;
use crate::{Error, setup};

#[derive(Clone, Debug)]
pub struct RunOptions {
    /// Path of the bed file's JSON header.
    pub bed: PathBuf,
    /// Output directory.
    pub out: PathBuf,
    /// Wave height (trough to crest) in metres at the wave-maker.
    pub height: f64,
    /// Wave period in seconds.
    pub period: f64,
    /// Still-water level in metres above mean sea level.
    pub tide: f64,
    /// Simulated seconds; `None` plans it (see [`Plan::duration`]).
    pub duration: Option<f64>,
    /// Seconds between output frames.
    pub frame_interval: f64,
    /// Manning roughness in s/m^(1/3); zero switches friction off.
    pub manning: f64,
    /// Use the dispersive (Serre-Green-Naghdi) equations with the fifth-order scheme.
    /// `false` runs plain shallow water with the MC limiter, in which tall waves steepen
    /// into shocks wherever they are.
    pub dispersive: bool,
    /// Follow breaking fronts and give them an eddy viscosity (`wavecore::Breaking::viscosity`),
    /// so broken waves lose height on their way to the shore as the laboratory's do. Only with
    /// `dispersive`. Off by default: it breaks a plunging laboratory wave early, and has not
    /// been tried on a reef (docs/ocean/surf-zone.md).
    pub breaking_viscosity: bool,
    /// Plain shallow water shoreward of this break line, the rest dispersive as usual
    /// ([`Solver::with_shallow_cells`]), so broken waves dissipate as shocks instead of going
    /// on as smooth bores. The line comes from an earlier run of the same bed and swell without
    /// it ([`BreakLine::from_run`]), so the break itself cannot move. Only with `dispersive`,
    /// and not with `breaking_viscosity` or a hand-off. Experimental (docs/ocean/surf-zone.md).
    pub shallow_inside: Option<BreakLine>,
    /// Run the swell's crossing on cells twice as large and only the reef on the bed's own
    /// cells, driven by the coarse run (see [`Fine`]); `false` runs everything on one grid.
    pub nested: bool,
    /// Threads the solver runs on; only used to estimate how long the run takes.
    pub threads: usize,
    /// The run is on macOS's efficiency cores (background priority), which are cool but about
    /// 3.5 times slower; only used to estimate how long the run takes.
    pub background: bool,
    /// Refuse to start a run estimated to take longer than this many seconds of wall-clock time
    /// ([`estimate_seconds`]). `None` starts anything.
    pub budget_seconds: Option<f64>,
    /// Stop after this many seconds of wall-clock time and keep what has been simulated, as a
    /// valid run marked `truncated`. `None` runs to the end. With [`RunOptions::budget_seconds`]
    /// it is the guard that keeps a run from using a laptop for longer than intended: the
    /// budget refuses what is seen coming, this stops what was not.
    pub max_wall_seconds: Option<f64>,
    /// Save lines of the sea, each when the first crest of the settled sea passes a point on
    /// it, for `wavesim slice` to break that wave with its full shape.
    pub handoff: Vec<HandoffLine>,
}

/// Where the forcing goes and how long to run, worked out from the bed and the options.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Plan {
    /// Columns at the offshore end of the bed that the run leaves out: the wave-maker and its
    /// sponge do not need them.
    pub crop: usize,
    /// Position of the wave-maker line in metres along +x of the bed file (not of the cropped
    /// run).
    pub maker_x: f64,
    /// Still-water depth at the maker, along the middle row.
    pub maker_depth: f64,
    /// The shallowest still-water depth along the wave-maker line.
    pub maker_depth_min: f64,
    /// The second harmonic a sinusoid leaves out there, relative to the wave, at the shallowest
    /// point of the line; at most [`MAX_SECOND_HARMONIC`].
    pub second_harmonic: f64,
    /// Wavelength at the maker in metres.
    pub wavelength: f64,
    /// Width in cells of the offshore sponge.
    pub sponge_offshore: usize,
    /// Simulated seconds: the options' duration, or else long enough for the swell to ramp up
    /// ([`RAMP_PERIODS`]), reach the shore along the middle row at its group speed, settle
    /// ([`SETTLE_PERIODS`]) and break [`BREAKS_SHOWN`] more times, which the statistics record.
    pub duration: f64,
}

/// The largest second harmonic, relative to the wave, that the sinusoidal wave-maker may leave
/// out where it stands.
///
/// A wave of finite height has sharper crests and flatter troughs than a sinusoid: to second
/// order (Stokes) a second harmonic is bound to it, and it grows quickly as the water gets
/// shallow (the Ursell number). Where it is large, as on a shelf a swell has to cross before
/// it reaches the reef, the sinusoid is the wrong wave: it sheds the harmonic it lacks as a
/// free wave, which beats with the swell and moves where the waves break. So the wave-maker
/// goes no shallower than where that harmonic is a tenth of the wave, and the shoaling that
/// steepens the swell from there on is the model's own.
pub const MAX_SECOND_HARMONIC: f64 = 0.10;

/// How many waves the statistics of a planned run record, once the surf zone has settled.
pub const BREAKS_SHOWN: f64 = 4.0;

/// The swell ramps up over this many periods. A gentle start stirs up less slow sloshing.
pub const RAMP_PERIODS: f64 = 4.0;

/// Periods a planned run waits after the first full-height wave reaches the shore before the
/// statistics start. On the Pipeline reef the waves 130 m out were still shrinking, by 4.6, 4.0,
/// 3.6, 3.4, 3.3 and 3.1 m, five periods after the first full one arrived, and the mean level
/// was still sloshing by 0.3 m: the surf zone's setup and its slow motions take a while to form.
pub const SETTLE_PERIODS: f64 = 4.0;

/// Amplitude of the second harmonic bound to a Stokes wave of amplitude `a` and wavenumber `k`
/// in still-water depth `h`, relative to `a`: `(ka/4) cosh(kh) (2 + cosh 2kh) / sinh^3(kh)`.
/// It tends to `ka/2` in deep water and to `3a / (4 k^2 h^3)` in shallow water.
pub fn second_harmonic(a: f64, k: f64, h: f64) -> f64 {
    let kh = k * h;
    0.25 * k * a * kh.cosh() * (2.0 + (2.0 * kh).cosh()) / kh.sinh().powi(3)
}

/// Where the fine grid of a nested run goes, worked out from the bed and the options.
///
/// The coarse run carries the swell from its wave-maker across the shelf on cells twice as
/// large, where the fifth-order scheme keeps its height; the fine run covers the reef and the
/// shore, across the bed's whole width, on the bed's own cells. Along its offshore edge a
/// relaxation zone pulls it towards the coarse run, which brings the swell in and lets what the
/// reef sends back out. Its sides are walls in the same places as the coarse run's, so the two
/// mirror the bed alike; relaxing the sides towards the coarse run instead imposed the coarse
/// surf zone, which it cannot resolve, on the fine one.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Fine {
    /// First column of the bed file that the fine grid covers; it runs to the last. A wavelength
    /// at `edge_depth` seaward of where the reef begins, or further where a hand-off point needs
    /// more of its line behind it (see `RunOptions::handoff`).
    pub x0: usize,
    /// The still-water depth that sets where the reef begins: the deeper of
    /// [`FINE_DEPTH_PER_HEIGHT`] wave heights, and the depth where the swell is
    /// [`CELLS_PER_WAVELENGTH`] coarse cells long. The relaxation zone lies seaward of it.
    pub edge_depth: f64,
    /// Width in fine cells of the relaxation zone along the offshore edge: a wavelength at
    /// `edge_depth`.
    pub zone_offshore: usize,
    /// When the fine run starts, in simulated seconds: two periods before the swell's leading
    /// edge reaches it at the group speed. Until then its water is still.
    pub start: f64,
}

/// The grids of a run: the one with the wave-maker, and for a nested run the fine one.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Layout {
    /// The grid with the wave-maker: the bed's own cells, or twice as large for a nested run.
    pub coarse: Plan,
    pub fine: Option<Fine>,
}

/// A nested run's fine grid starts no shallower than this many wave heights, so that the coarse
/// run never breaks inside the zone that drives the fine one. The breaking switch starts to act
/// where the crest is 0.43 of the still-water depth; a shoaled crest is about 0.7 wave heights
/// up, so that is about 1.6 wave heights of water, and this leaves half as much again. The run
/// checks it: it warns if the swell broke inside the zone after all.
pub const FINE_DEPTH_PER_HEIGHT: f64 = 2.5;

/// ...and no shallower than where the swell is this many coarse cells long, which the
/// fifth-order scheme carries a kilometre without losing height.
pub const CELLS_PER_WAVELENGTH: f64 = 20.0;

pub(crate) const SPONGE_STRENGTH: f64 = 1.5;
pub(crate) const SIGMA_CELLS: f64 = 2.0;

fn validate(opts: &RunOptions) -> Result<(), Error> {
    let positive = [
        ("height", opts.height),
        ("period", opts.period),
        ("duration", opts.duration.unwrap_or(1.0)),
        ("frame interval", opts.frame_interval),
    ];
    for (name, v) in positive {
        if !(v.is_finite() && v > 0.0) {
            return Err(setup(format!("{name} must be a positive number, got {v}")));
        }
    }
    if !(opts.manning.is_finite() && opts.manning >= 0.0 && opts.tide.is_finite()) {
        return Err(setup("manning must be >= 0 and tide must be a number"));
    }
    if opts.breaking_viscosity && !opts.dispersive {
        return Err(setup(
            "the breaking viscosity follows the dispersive model's breaking fronts; plain \
             shallow water (--dispersive false) has none, its shocks are the breaking",
        ));
    }
    if opts.breaking_viscosity && !opts.handoff.is_empty() {
        return Err(setup(
            "a run with the breaking viscosity cannot hand a wave over yet: the slice brings its \
             swell in without it, and the two would disagree about the wave",
        ));
    }
    if opts.shallow_inside.is_some() {
        if !opts.dispersive {
            return Err(setup(
                "shallow water inside the break changes a dispersive run; with --dispersive \
                 false the whole run is shallow water already",
            ));
        }
        if opts.breaking_viscosity {
            return Err(setup(
                "shallow water inside the break and the breaking viscosity are two different \
                 fixes for the surf zone; choose one",
            ));
        }
        if !opts.handoff.is_empty() {
            return Err(setup(
                "a run with shallow water inside the break cannot hand a wave over: the slice \
                 would break the wave its own way",
            ));
        }
    }
    Ok(())
}

/// Decide where the wave-maker and the sponge go, and how long to run.
///
/// Coming from offshore, the wave-maker goes in the last column before the second harmonic a
/// sinusoid leaves out exceeds [`MAX_SECOND_HARMONIC`] anywhere along the line: as close to the
/// reef as a sinusoid is still the right wave.
pub fn plan(bed: &Bed, opts: &RunOptions) -> Result<Plan, Error> {
    validate(opts)?;
    let grid = bed.grid();
    let shifted = bed.bathymetry(opts.tide);
    let depth = |i: usize, j: usize| -shifted.b[grid.idx(GHOST + i, GHOST + j)];
    let shallowest = |i: usize| {
        (0..grid.ny)
            .map(|j| depth(i, j))
            .fold(f64::INFINITY, f64::min)
    };
    let omega = std::f64::consts::TAU / opts.period;
    let a = opts.height / 2.0;
    // The dispersive model has no wave of this frequency once omega^2 h / g reaches 3.
    let too_short = |h: f64| opts.dispersive && omega * omega * h / G >= 3.0;
    let harmonic = |h: f64| second_harmonic(a, linear_wave(omega, h, opts.dispersive).k, h);
    let sinusoid_fits = |h: f64| h > 0.0 && !too_short(h) && harmonic(h) <= MAX_SECOND_HARMONIC;

    let offshore = shallowest(0);
    if too_short(offshore) {
        return Err(setup(format!(
            "a {} s wave is too short for the dispersive model in the {offshore:.1} m of water \
             offshore; use a longer --period, or a bed clipped shallower offshore",
            opts.period
        )));
    }
    if !sinusoid_fits(offshore) {
        return Err(setup(format!(
            "the bed is only {offshore:.1} m deep at its offshore edge at this tide, where a {} m, \
             {} s swell is far from a sinusoid (its second harmonic is {:.0}% of it, the limit is \
             {:.0}%); fetch a bed that reaches deeper water (offshore_m in spots.toml)",
            opts.height,
            opts.period,
            100.0 * harmonic(offshore.max(1e-3)),
            100.0 * MAX_SECOND_HARMONIC
        )));
    }
    let i = (1..grid.nx)
        .find(|&i| !sinusoid_fits(shallowest(i)))
        .map_or(grid.nx - 1, |i| i - 1);
    let maker_x = (i as f64 + 0.5) * grid.dx;
    let h = depth(i, grid.ny / 2);
    let wavelength = std::f64::consts::TAU / linear_wave(omega, h, opts.dispersive).k;

    let sponge_offshore =
        ((1.5 * wavelength / grid.dx).ceil() as usize).clamp(4, (grid.nx / 3).max(4));
    let needed = sponge_offshore as f64 * grid.dx + 4.0 * SIGMA_CELLS * grid.dx;
    if maker_x < needed {
        return Err(setup(format!(
            "no room for the offshore sponge: the wave-maker would sit at x = {maker_x:.0} m but \
             needs {needed:.0} m behind it; fetch a bed that reaches further offshore"
        )));
    }

    // Time for the swell to reach the shore along the middle row, at its linear group speed
    // (in water at least half a metre deep, so the last cells before the shore do not count
    // for more than they should).
    let travel: f64 = (i..grid.nx)
        .map(|n| depth(n, grid.ny / 2))
        .take_while(|&d| d > 0.0)
        .map(|d| grid.dx / linear_wave(omega, d.max(0.5), opts.dispersive).group_speed)
        .sum();
    let duration = opts
        .duration
        .unwrap_or((RAMP_PERIODS + SETTLE_PERIODS + BREAKS_SHOWN) * opts.period + travel);

    Ok(Plan {
        crop: ((maker_x - needed) / grid.dx).floor() as usize,
        maker_x,
        maker_depth: h,
        maker_depth_min: shallowest(i),
        second_harmonic: harmonic(shallowest(i)),
        wavelength,
        sponge_offshore,
        duration,
    })
}

/// Lay out the grids of a run: [`plan`] alone, or for a nested run the plan on cells twice
/// as large and the [`Fine`] grid.
pub fn layout(bed: &Bed, opts: &RunOptions) -> Result<Layout, Error> {
    if !opts.nested {
        return Ok(Layout {
            coarse: plan(bed, opts)?,
            fine: None,
        });
    }
    let coarse_bed = bed.coarsen(2);
    let coarse = plan(&coarse_bed, opts)?;
    let (grid, dxc) = (bed.grid(), coarse_bed.header.dx);
    let shifted = bed.bathymetry(opts.tide);
    let depth = |i: usize, j: usize| -shifted.b[grid.idx(GHOST + i, GHOST + j)];
    let shallowest = |i: usize| {
        (0..grid.ny)
            .map(|j| depth(i, j))
            .fold(f64::INFINITY, f64::min)
    };
    let omega = std::f64::consts::TAU / opts.period;
    let wavelength = |h: f64| std::f64::consts::TAU / linear_wave(omega, h, opts.dispersive).k;

    let cells = wavelength(coarse.maker_depth) / dxc;
    if cells < CELLS_PER_WAVELENGTH {
        return Err(setup(format!(
            "on cells of {dxc} m a {} s swell is only {cells:.0} cells long even at the wave-maker, \
             too coarse to carry it ({CELLS_PER_WAVELENGTH} are needed); run on one grid with \
             --single",
            opts.period
        )));
    }
    // The depth where the swell is CELLS_PER_WAVELENGTH coarse cells long; wavelength grows
    // with depth, so step down from the maker's depth until it is shorter.
    let mut resolved = coarse.maker_depth;
    while resolved > 0.5 && wavelength(resolved - 0.1) >= CELLS_PER_WAVELENGTH * dxc {
        resolved -= 0.1;
    }
    let edge_depth = (FINE_DEPTH_PER_HEIGHT * opts.height).max(resolved);
    let lambda = wavelength(edge_depth);
    let zone_offshore = (lambda / grid.dx).ceil() as usize;

    // The fine grid must not reach back into the wave-maker's own bump.
    let near_field = ((coarse.maker_x + 6.0 * SIGMA_CELLS * dxc) / grid.dx).ceil() as usize;
    let edge = (near_field..grid.nx)
        .find(|&i| shallowest(i) < edge_depth)
        .ok_or_else(|| setup("the water never gets shallow enough for a reef to break on"))?;
    let mut x0 = edge.saturating_sub(zone_offshore).max(near_field);
    // Every hand-off point needs the line behind it inside the fine grid: start the grid that
    // much further offshore where one does, rather than make it hand off shallower. On Pipeline
    // a 2.5 m, 16 s swell could otherwise hand over at no more than 6.5 m on y = 421.5 m, where
    // its crest had already set off the breaking switch.
    for &line in &opts.handoff {
        if let Some((_, at)) = handoff_point(bed, opts.tide, line) {
            let need = (handoff_reach(opts.period, line.depth) / grid.dx).ceil() as usize;
            x0 = x0.min(at.saturating_sub(need).max(near_field));
        }
    }
    if grid.nx - x0 < 2 * zone_offshore {
        return Err(setup(format!(
            "the fine grid would be only {} cells long, with a relaxation zone of {zone_offshore}; \
             use a bed that reaches further onshore, or run on one grid with --single",
            grid.nx - x0
        )));
    }

    // The swell's leading edge leaves the maker at the start and reaches x0 at its group speed.
    let maker = (coarse.maker_x / grid.dx) as usize;
    let travel: f64 = (maker..x0)
        .map(|i| {
            grid.dx
                / linear_wave(omega, depth(i, grid.ny / 2).max(0.5), opts.dispersive).group_speed
        })
        .sum();
    let start = (travel - 2.0 * opts.period).max(0.0).min(coarse.duration);

    Ok(Layout {
        coarse,
        fine: Some(Fine {
            x0,
            edge_depth,
            zone_offshore,
            start,
        }),
    })
}

/// The beds the grids of `layout` run on: the coarse one, cropped, and the fine one.
///
/// Water seaward of the wave-maker deeper than the deepest point along its line is flattened to
/// that depth: it is only the sponge's, and on the Pipeline bed it was 39 m where the maker
/// stands in 27, which set the coarse grid's time step.
pub(crate) fn beds(bed: &Bed, layout: &Layout) -> (Bed, Option<Bed>) {
    let p = layout.coarse;
    let (mut coarse, fine) = match layout.fine {
        None => (bed.crop_x(p.crop), None),
        Some(f) => (bed.coarsen(2).crop_x(p.crop), Some(bed.crop_x(f.x0))),
    };
    let (nx, dx) = (coarse.header.nx, coarse.header.dx);
    let maker = ((p.maker_x / dx) as usize)
        .saturating_sub(p.crop)
        .min(nx - 1);
    let floor = coarse
        .elevation
        .chunks(nx)
        .map(|row| row[maker])
        .fold(f32::INFINITY, f32::min);
    for row in coarse.elevation.chunks_mut(nx) {
        for z in &mut row[..maker] {
            *z = z.max(floor);
        }
    }
    (coarse, fine)
}

/// A rough guess of how long a run will take in wall-clock seconds, so that a long one can be
/// refused before it starts (`run::wall_seconds` for each grid). It was calibrated on
/// the nested Pipeline run (319 x 200 cells of 6 m, then 179 x 400 of 3 m, 328 simulated seconds)
/// took 11.7 minutes on 3 threads on the efficiency cores, which are 3.5 times slower than the
/// others; a grid too small to share out runs on one thread. It errs long, by up to twice for a
/// thin 1D grid; the wall-clock limit catches what it gets wrong.
pub fn estimate_seconds(bed: &Bed, opts: &RunOptions, layout: &Layout) -> f64 {
    let stage = |bed: &Bed, seconds: f64| {
        wall_seconds(
            bed,
            opts.tide,
            seconds,
            opts.dispersive,
            opts.threads,
            opts.background,
        )
    };
    let (coarse, fine) = beds(bed, layout);
    let duration = layout.coarse.duration;
    let mut seconds = stage(&coarse, duration);
    if let (Some(fine), Some(f)) = (fine, layout.fine) {
        seconds += stage(&fine, duration - f.start);
    }
    seconds
}

/// The solver for `bed`, a crop whose first column starts `x0` metres into the bed file.
pub(crate) fn solver_for(bed: &Bed, x0: f64, opts: &RunOptions) -> Solver {
    let solver = Solver::new(bed.grid(), bed.bathymetry(opts.tide)).with_manning(opts.manning);
    if opts.dispersive {
        let mut dispersion = Dispersion::default();
        if opts.breaking_viscosity {
            dispersion.breaking.viscosity = Some(EddyViscosity::default());
        }
        let solver = solver.with_order(Order::Fifth).with_dispersion(dispersion);
        match &opts.shallow_inside {
            Some(line) => {
                let cells = line.shoreward(&bed.grid(), x0);
                solver.with_shallow_cells(cells)
            }
            None => solver,
        }
    } else {
        solver
    }
}

pub(crate) fn model(opts: &RunOptions) -> &'static str {
    if opts.dispersive && opts.breaking_viscosity {
        "Serre-Green-Naghdi (flat-bed operator), hybrid breaking with followed fronts and \
         Kennedy et al.'s eddy viscosity, fifth-order upwind-biased scheme"
    } else if opts.dispersive && opts.shallow_inside.is_some() {
        "Serre-Green-Naghdi (flat-bed operator), hybrid breaking, plain shallow water shoreward \
         of an earlier run's break line, fifth-order upwind-biased scheme"
    } else if opts.dispersive {
        "Serre-Green-Naghdi (flat-bed operator), hybrid breaking, fifth-order upwind-biased scheme"
    } else {
        "nonlinear shallow water, MC limiter, non-dispersive"
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use wavecore::State;

    use super::super::breaks::tests::line as break_line;
    use super::*;

    #[test]
    fn the_breaking_viscosity_switch_reaches_the_solver_and_only_then() {
        let bed = Bed {
            header: Bed::header_for("flat", 20, 10, 2.0, 2.0),
            elevation: vec![-3.0; 200],
        };
        let mut opts = RunOptions {
            bed: PathBuf::new(),
            out: PathBuf::new(),
            height: 0.2,
            period: 8.0,
            tide: 0.0,
            duration: None,
            frame_interval: 5.0,
            manning: 0.0,
            dispersive: true,
            breaking_viscosity: false,
            shallow_inside: None,
            nested: false,
            threads: 1,
            background: false,
            budget_seconds: None,
            max_wall_seconds: None,
            handoff: Vec::new(),
        };
        let viscosity = |opts: &RunOptions| {
            solver_for(&bed, 0.0, opts)
                .dispersion()
                .expect("dispersive")
                .breaking
                .viscosity
        };
        assert_eq!(viscosity(&opts), None);
        opts.breaking_viscosity = true;
        assert_eq!(viscosity(&opts), Some(EddyViscosity::default()));
    }

    pub(crate) fn plain_options() -> RunOptions {
        RunOptions {
            bed: PathBuf::new(),
            out: PathBuf::new(),
            height: 2.0,
            period: 13.0,
            tide: 0.0,
            duration: None,
            frame_interval: 5.0,
            manning: 0.0,
            dispersive: true,
            breaking_viscosity: false,
            shallow_inside: None,
            nested: true,
            threads: 1,
            background: false,
            budget_seconds: None,
            max_wall_seconds: None,
            handoff: Vec::new(),
        }
    }

    #[test]
    fn shallow_water_inside_the_break_needs_the_dispersive_model_and_no_other_fix() {
        let mut opts = plain_options();
        opts.shallow_inside = Some(break_line());
        assert!(validate(&opts).is_ok());
        for change in [
            |o: &mut RunOptions| o.dispersive = false,
            |o: &mut RunOptions| o.breaking_viscosity = true,
            |o: &mut RunOptions| o.handoff = vec![HandoffLine { y: 3.0, depth: 2.0 }],
        ] {
            let mut o = opts.clone();
            change(&mut o);
            assert!(validate(&o).is_err());
        }
    }

    #[test]
    fn the_shallow_cells_reach_the_solver_in_the_crops_own_frame() {
        let bed = Bed {
            header: Bed::header_for("flat", 8, 4, 2.0, 2.0),
            elevation: vec![-3.0; 32],
        };
        let mut opts = plain_options();
        opts.shallow_inside = Some(break_line());
        // The same crop as the earlier run's fine grid: the solver holds what the line says,
        // which it shows as a dispersive model that, left at rest, stays at rest either way.
        let solver = solver_for(&bed, 100.0, &opts);
        assert!(solver.dispersion().is_some());
        let mut s = State::lake_at_rest(&bed.grid(), &solver.bed, 0.0);
        solver.step(&mut s, 0.1);
        assert!(s.max_abs_momentum(&bed.grid()) < 1e-12);
        assert!(model(&opts).contains("plain shallow water shoreward"));
    }
}
