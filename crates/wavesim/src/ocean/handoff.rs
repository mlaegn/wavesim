//! Handing a wave of a swell to the slice solver before it breaks (see `crate::approach` for how
//! and why): a run saves the line a crest is on as it passes a chosen depth, and a slice reads it
//! back; or the main model brings the swell in along one line alone.

use std::path::PathBuf;

use wavecore::{GHOST, Sponge, State, WaveMaker, linear_wave};
use waveio::{BED_FORMAT, Bed, BedHeader, Frame};

use super::plan::{
    Layout, RAMP_PERIODS, RunOptions, SETTLE_PERIODS, SIGMA_CELLS, SPONGE_STRENGTH, beds, plan,
    solver_for,
};
use crate::approach::{Approach, interpolate};
use crate::run::Stage;
use crate::{Error, setup};

/// Where a run saves a wave for the slice solver: the line `y` metres along the shore, at the
/// last point of it, coming from offshore, after which the water stays shallower than `depth`.
#[derive(Clone, Copy, Debug)]
pub struct HandoffLine {
    pub y: f64,
    pub depth: f64,
}

/// Watches one line of a grid, once the sea has settled, for the first crest to pass the
/// hand-off point, and keeps the line at that moment for `handoff_y<y>.json` in the run: the
/// surface above still water and the velocity along the line, `hu / h`, at every cell, in the
/// bed file's frame. The velocity across the line is left out; a slice is two-dimensional. The
/// file is written when the run ends, with where the settled sea broke seaward of the point, if
/// it did (see [`Catch::finish`]), and the swell and tide it came from: its surface and bed are
/// relative to still water at that tide, and a slice must put it over the same water.
pub(crate) struct Catch {
    pub(crate) line: HandoffLine,
    /// The run's still-water level above mean sea level, and its swell's height (crest to
    /// trough at the wave-maker).
    tide: f64,
    height: f64,
    path: PathBuf,
    /// The grid's `x = 0` in the bed file's frame.
    offset: f64,
    row: usize,
    at: usize,
    history: [f64; 3],
    /// The swell's period, and the highest the surface has been at the hand-off point since a
    /// period before the sea settled: a crest counts only if it is at least
    /// [`CREST_SHARE`] of that, so a small ripple between waves is not taken for one.
    period: f64,
    highest: f64,
    /// The line, once saved.
    pub(crate) doc: Option<serde_json::Value>,
}

/// How high, relative to the highest crest at the hand-off point over the last period or more,
/// a crest must be for a run to save the line as it passes. A 3.5 m, 16 s swell on Pipeline
/// sent a ripple 6 cm high past the point first, which a bare rise-and-fall above still water
/// took for the wave.
const CREST_SHARE: f64 = 0.8;

/// The row of `bed` that `line` runs along, and the column of its hand-off point there: the last
/// one, coming from offshore, after which the water stays shallower than `line.depth` at `tide`.
/// `None` if there is none inside the grid.
pub(crate) fn handoff_point(bed: &Bed, tide: f64, line: HandoffLine) -> Option<(usize, usize)> {
    let g = bed.grid();
    let b = bed.bathymetry(tide);
    let row = ((line.y / g.dy).floor().max(0.0) as usize).min(g.ny - 1);
    let depth = |i: usize| -b.b[g.idx(GHOST + i, GHOST + row)];
    let wet = (0..g.nx).take_while(|&i| depth(i) > 0.0).count();
    let mut at = wet.saturating_sub(1);
    while at > 0 && depth(at - 1) < line.depth {
        at -= 1;
    }
    (at > 0 && depth(at) < line.depth).then_some((row, at))
}

/// How much of the line behind a hand-off point `depth` deep a slice needs: back to the trough
/// behind the wave, half a wavelength, and its taper, 0.15 of one, and 10 m more, with a margin
/// for a crest that has passed the point.
pub(crate) fn handoff_reach(period: f64, depth: f64) -> f64 {
    let wavelength = std::f64::consts::TAU
        / wavecore::linear_wave(std::f64::consts::TAU / period, depth, true).k;
    0.75 * wavelength + 10.0
}

impl Catch {
    /// The hand-off point on the grid of `bed` (the one the run will follow it on, its seabed as
    /// the solver will have it at `tide`), checked before the run starts.
    pub(crate) fn new(
        bed: &Bed,
        tide: f64,
        line: HandoffLine,
        offset: f64,
        (height, period): (f64, f64),
        dir: &std::path::Path,
    ) -> Result<Self, Error> {
        let g = bed.grid();
        let (row, at) = handoff_point(bed, tide, line).ok_or_else(|| {
            setup(format!(
                "along y = {} m the water never stays shallower than {} m before the shore, \
                 inside the grid",
                line.y, line.depth
            ))
        })?;
        // A nested run starts its fine grid far enough offshore for this (see [`layout`]),
        // unless the wave-maker is in the way; refuse now rather than after the run. A 2.5 m,
        // 16 s swell handed over at 9 m on Pipeline ran 11 minutes and saved a line the slice
        // then refused.
        let need = handoff_reach(period, line.depth);
        let behind = at as f64 * g.dx;
        if behind < need {
            return Err(setup(format!(
                "along y = {} m the {} m hand-off point is only {behind:.0} m inside the grid, \
                 and a slice needs about {need:.0} m of the line behind it; hand off at a \
                 shallower --handoff-depth",
                line.y, line.depth
            )));
        }
        Ok(Self {
            line,
            tide,
            height,
            path: dir.join(format!("handoff_y{}.json", line.y)),
            offset,
            row,
            at,
            history: [0.0; 3],
            period,
            highest: 0.0,
            doc: None,
        })
    }

    /// Look at the line after a step; save it if, after `settled`, a crest has just passed.
    pub(crate) fn check(&mut self, stage: &Stage, settled: f64) -> Result<(), Error> {
        if self.doc.is_some() {
            return Ok(());
        }
        let g = stage.bed.grid();
        let (s, b) = (&stage.state, &stage.solver.bed.b);
        let k = |i: usize| g.idx(GHOST + i, GHOST + self.row);
        let eta = |i: usize| s.h[k(i)] + b[k(i)];
        self.history = [self.history[1], self.history[2], eta(self.at)];
        if s.time >= settled - self.period {
            self.highest = self.highest.max(self.history[2]);
        }
        let [a, top, c] = self.history;
        let crest = top > a && c < top && top > 0.0 && top >= CREST_SHARE * self.highest;
        if s.time < settled || !crest {
            return Ok(());
        }
        let x = |i: usize| self.offset + (i as f64 + 0.5) * g.dx;
        let doc = serde_json::json!({
            "format": "wavesim-handoff",
            "version": 1,
            "tide_m": self.tide,
            "wave_height_m": self.height,
            "wave_period_s": self.period,
            "y": self.line.y,
            "row_y": (self.row as f64 + 0.5) * g.dy,
            "depth": self.line.depth,
            "time": s.time,
            "crest": x(self.at),
            "x": (0..g.nx).map(x).collect::<Vec<_>>(),
            "eta": (0..g.nx).map(|i| if s.h[k(i)] > 1e-3 { eta(i) } else { 0.0 }).collect::<Vec<_>>(),
            "ubar": (0..g.nx)
                .map(|i| if s.h[k(i)] > 1e-3 { s.hu[k(i)] / s.h[k(i)] } else { 0.0 })
                .collect::<Vec<_>>(),
            "bed": (0..g.nx).map(|i| b[k(i)]).collect::<Vec<_>>(),
        });
        self.doc = Some(doc);
        Ok(())
    }

    /// Write the saved line, once the run has ended on `stage`, the grid it was watched on. If
    /// the waves broke anywhere seaward of the hand-off point on its row in the settled sea (a
    /// cell the run counts as breaking, at any step of the last [`super::plan::BREAKS_SHOWN`] periods), from
    /// column `from` on (past the fine grid's relaxation zone, whose waves are the coarse run's,
    /// or the wave-maker's own bump; at the fine grid's very edge a 5 m swell on Pipeline read
    /// as breaking 17% of the time, in 24 m of water), the
    /// saved wave had already broken once: the file says where (`broke_seaward_at`, in the bed
    /// file's frame), a slice refuses it, and the warning returned says so. A crest's height
    /// alone does not show this, since a wave that has broken and re-formed is low again: on
    /// Pipeline a 5 m swell broke on the outer reef at y = 511.5 m, 57 m seaward of its 12 m
    /// hand-off point. `None` for a line never saved.
    pub(crate) fn finish(&self, stage: &Stage, from: usize) -> Result<Option<String>, Error> {
        let Some(doc) = &self.doc else {
            return Ok(None);
        };
        let g = stage.bed.grid();
        let first =
            (from..self.at).find(|&i| stage.stats.breaking_seconds[self.row * g.nx + i] > 0.0);
        let x = first.map(|i| self.offset + (i as f64 + 0.5) * g.dx);
        let mut doc = doc.clone();
        doc["broke_seaward_at"] = serde_json::json!(x);
        let text = serde_json::to_string(&doc).expect("numbers serialise");
        std::fs::write(&self.path, text + "\n")
            .map_err(|e| setup(format!("{}: {e}", self.path.display())))?;
        Ok(first.map(|i| {
            format!(
                "along y = {} m the waves broke {:.0} m seaward of the {} m hand-off point, so the \
                 wave saved there had already broken once and a slice will refuse it",
                self.line.y,
                (self.at - i) as f64 * g.dx,
                self.line.depth
            )
        }))
    }
}

/// A swell `height` high (crest to trough at the wave-maker) and `period` long, run by the main
/// model along one line of real bed, `(x, z)` with `z` up from still water, on cells `cell`
/// wide, exactly as `wavesim run` runs it: the same wave-maker placement, sponge, ramp and
/// breaking switch. Once the waves have reached the shore and the surf zone has had
/// [`SETTLE_PERIODS`] to settle, the next crest to pass the last point where the water is
/// `handoff_depth` deep is handed over, with the main model's whole line at that moment.
///
/// The breaking switch stays on here, unlike in [`crate::approach::approach`]: the waves ahead break, and the
/// surf zone they make is part of the sea the followed wave runs into. At the hand-off the
/// followed crest should still be well under 0.3 of the depth, where the switch starts; the
/// returned [`Approach::eta_ratio`] says how far under.
pub fn swell(
    line: &[(f64, f64)],
    cell: f64,
    height: f64,
    period: f64,
    handoff_depth: f64,
) -> Result<Approach, Error> {
    let (x0, x1) = (line[0].0, line[line.len() - 1].0);
    let nx = ((x1 - x0) / cell).floor() as usize;
    let ny = 4;
    let z_at = |x: f64| {
        interpolate(
            &line.iter().map(|p| p.0).collect::<Vec<_>>(),
            &line.iter().map(|p| p.1).collect::<Vec<_>>(),
            x,
        )
    };
    let row: Vec<f32> = (0..nx)
        .map(|i| z_at(x0 + (i as f64 + 0.5) * cell) as f32)
        .collect();
    let bed = Bed {
        header: BedHeader {
            format: BED_FORMAT.into(),
            version: 1,
            name: "line".into(),
            description: String::new(),
            nx,
            ny,
            dx: cell,
            dy: cell,
            data: String::new(),
            dtype: "f32-le".into(),
            layout: "row-major, y outer (increasing), x inner (increasing)".into(),
            units: "metres above mean sea level; negative is underwater".into(),
            frame: Frame {
                crs: String::new(),
                origin_easting: 0.0,
                origin_northing: 0.0,
                x_bearing_deg: 0.0,
                note: String::new(),
            },
            stats: serde_json::Value::Null,
            source: serde_json::Value::Null,
        },
        elevation: (0..ny).flat_map(|_| row.iter().copied()).collect(),
    };
    let opts = RunOptions {
        bed: PathBuf::new(),
        out: PathBuf::new(),
        height,
        period,
        tide: 0.0,
        duration: None,
        frame_interval: 1.0,
        manning: 0.0,
        dispersive: true,
        // The slice's swell comes in without it, as the 2D runs it is checked against did.
        breaking_viscosity: false,
        shallow_inside: None,
        nested: false,
        threads: 1,
        background: false,
        budget_seconds: None,
        max_wall_seconds: None,
        handoff: Vec::new(),
    };
    let p = plan(&bed, &opts)?;
    let (cropped, _) = beds(
        &bed,
        &Layout {
            coarse: p,
            fine: None,
        },
    );
    let grid = cropped.grid();
    let offset = x0 + p.crop as f64 * cell;
    let maker = WaveMaker {
        x: p.maker_x - p.crop as f64 * cell,
        amplitude: height / 2.0,
        period,
        angle: 0.0,
        sigma: SIGMA_CELLS * cell,
        ramp_periods: RAMP_PERIODS,
    };
    let solver = solver_for(&cropped, 0.0, &opts)
        .with_wavemaker(maker)
        .with_sponge(
            Sponge::new(p.sponge_offshore, SPONGE_STRENGTH).edges(true, false, false, false),
        );
    let mut s = State::lake_at_rest(&grid, &solver.bed, 0.0);
    let j = GHOST + ny / 2;
    let depth_of = |i: usize| -solver.bed.b[grid.idx(GHOST + i, j)];

    // The hand-off point: the last cell, coming from offshore, after which the water stays
    // shallower than `handoff_depth` all the way to the shore.
    let wet = (0..grid.nx).take_while(|&i| depth_of(i) > 0.0).count();
    let mut at = wet.saturating_sub(1);
    while at > 0 && depth_of(at - 1) < handoff_depth {
        at -= 1;
    }
    if at == 0 || depth_of(at) >= handoff_depth {
        return Err(Error::Setup(format!(
            "the water along the line never stays shallower than {handoff_depth} m before the shore"
        )));
    }
    let omega = std::f64::consts::TAU / period;
    let maker_cell = (p.maker_x / cell) as usize - p.crop;
    let travel: f64 = (maker_cell..=at)
        .map(|i| cell / linear_wave(omega, depth_of(i).max(0.5), true).group_speed)
        .sum();
    let ready = (RAMP_PERIODS + SETTLE_PERIODS) * period + travel;

    let k = |i: usize| grid.idx(GHOST + i, j);
    let mut history = [0.0_f64; 3];
    let mut steps = 0;
    loop {
        let dt = solver.stable_dt(&s);
        if !(dt.is_finite() && dt > 0.0) || s.time > ready + 4.0 * period {
            return Err(Error::Unstable {
                time: s.time,
                what: "the swell approach found no crest to hand over".into(),
            });
        }
        solver.step(&mut s, dt);
        steps += 1;
        history = [history[1], history[2], s.h[k(at)] - depth_of(at)];
        // The crest has just passed: the surface there rose and now falls.
        if s.time > ready
            && history[1] > history[0]
            && history[2] < history[1]
            && history[1] > 0.25 * height
        {
            break;
        }
    }
    let x: Vec<f64> = (0..grid.nx)
        .map(|i| offset + (i as f64 + 0.5) * cell)
        .collect();
    let eta: Vec<f64> = (0..grid.nx)
        .map(|i| (s.h[k(i)] - depth_of(i)).max(-depth_of(i)))
        .collect();
    let ubar: Vec<f64> = (0..grid.nx)
        .map(|i| {
            if s.h[k(i)] > 1e-3 {
                s.hu[k(i)] / s.h[k(i)]
            } else {
                0.0
            }
        })
        .collect();
    Ok(Approach {
        time: s.time,
        crest: x[at],
        x,
        eta,
        ubar,
        steps,
    })
}

/// A `wavesim-handoff` file, as `wavesim run --handoff-y` saves it.
#[derive(serde::Deserialize)]
struct HandoffFile {
    format: String,
    depth: f64,
    time: f64,
    crest: f64,
    x: Vec<f64>,
    eta: Vec<f64>,
    ubar: Vec<f64>,
    /// Where the settled sea broke seaward of the hand-off point, if it did (absent in files
    /// written before runs recorded it).
    #[serde(default)]
    broke_seaward_at: Option<f64>,
    /// The run's still-water level above mean sea level and its swell, absent in files written
    /// before runs recorded them; then they are read from the `run.json` beside the file.
    #[serde(default)]
    tide_m: Option<f64>,
    #[serde(default)]
    wave_period_s: Option<f64>,
    #[serde(default)]
    wave_height_m: Option<f64>,
}

/// A wave a 2D run saved for the slice solver, and what it was saved from.
#[derive(Clone, Debug)]
pub struct Saved {
    pub approach: Approach,
    /// The depth of the hand-off point.
    pub depth: f64,
    /// Where the run's waves broke seaward of the hand-off point, if they did.
    pub broke_seaward_at: Option<f64>,
    /// The run's still-water level above mean sea level: the saved surface and bed are relative
    /// to still water at this tide.
    pub tide: f64,
    /// The run's swell period, and its height (crest to trough at the wave-maker) if known.
    pub period: Option<f64>,
    pub height: Option<f64>,
}

impl Saved {
    /// The wave a 2D run saved for the slice solver (see `wavesim run --handoff-y`), with the
    /// depth it was saved at, where the run's waves broke seaward of that point, if they did, and
    /// the run's tide and swell. A file from before runs recorded the tide and swell takes them
    /// from the `run.json` beside it; without either, it is refused, since a slice at the wrong
    /// tide puts the wave over the wrong depth of water.
    pub fn read(path: &std::path::Path) -> Result<Saved, Error> {
        let text = std::fs::read_to_string(path)
            .map_err(|e| Error::Setup(format!("{}: {e}", path.display())))?;
        let f: HandoffFile = serde_json::from_str(&text)
            .map_err(|e| Error::Setup(format!("{}: not a wavesim-handoff: {e}", path.display())))?;
        if f.format != "wavesim-handoff"
            || f.x.len() < 2
            || f.x.len() != f.eta.len()
            || f.x.len() != f.ubar.len()
        {
            return Err(Error::Setup(format!(
                "{}: not a wavesim-handoff",
                path.display()
            )));
        }
        // A run saves its line on its own cells: `potential` takes the spacing as even, and the
        // interpolation takes x as increasing.
        let dx = f.x[1] - f.x[0];
        let even =
            f.x.windows(2)
                .all(|w| ((w[1] - w[0]) - dx).abs() <= 1e-6 * dx);
        if !(dx > 0.0 && even) {
            return Err(Error::Setup(format!(
                "{}: the line's x must increase in even steps, as a run's cells do",
                path.display()
            )));
        }
        // Older files: the run's own settings, from its header beside the file.
        let run: Option<serde_json::Value> = path
            .parent()
            .map(|dir| dir.join("run.json"))
            .and_then(|p| std::fs::read_to_string(p).ok())
            .and_then(|text| serde_json::from_str(&text).ok());
        let from_run = |key: &str| run.as_ref().and_then(|r| r["waves"][key].as_f64());
        let tide = f.tide_m.or_else(|| from_run("tide_m")).ok_or_else(|| {
            Error::Setup(format!(
                "{}: the file does not say at what tide it was saved, and there is no run.json \
                 beside it that does; save it again with a current `wavesim run --handoff-y`",
                path.display()
            ))
        })?;
        let approach = Approach {
            time: f.time,
            x: f.x,
            eta: f.eta,
            ubar: f.ubar,
            crest: f.crest,
            steps: 0,
        };
        Ok(Saved {
            approach,
            depth: f.depth,
            broke_seaward_at: f.broke_seaward_at,
            tide,
            period: f.wave_period_s.or_else(|| from_run("wave_period_s")),
            height: f.wave_height_m.or_else(|| from_run("wave_height_m")),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_saved_line_that_is_not_on_even_increasing_cells_or_has_gaps_is_refused() {
        let dir = std::env::temp_dir().join(format!("wavesim-handoff-bad-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let read = |x: &[f64], eta: &[f64]| {
            let doc = serde_json::json!({
                "format": "wavesim-handoff", "depth": 5.0, "time": 300.0, "crest": 2.0,
                "x": x, "eta": eta, "ubar": vec![0.0; x.len()], "tide_m": 0.0,
            });
            let path = dir.join("handoff.json");
            std::fs::write(&path, doc.to_string()).unwrap();
            Saved::read(&path).map(|_| ()).map_err(|e| e.to_string())
        };
        assert_eq!(read(&[0.0, 2.0, 4.0], &[0.0; 3]), Ok(()));
        let uneven = read(&[0.0, 2.0, 5.0], &[0.0; 3]).unwrap_err();
        assert!(uneven.contains("even steps"), "{uneven}");
        let backwards = read(&[4.0, 2.0, 0.0], &[0.0; 3]).unwrap_err();
        assert!(backwards.contains("even steps"), "{backwards}");
        let single = read(&[0.0], &[0.0]).unwrap_err();
        assert!(single.contains("not a wavesim-handoff"), "{single}");
        // JSON has no NaN: a writer puts null, which is refused as it is read.
        let nan = read(&[0.0, 2.0, 4.0], &[0.0, f64::NAN, 0.0]).unwrap_err();
        assert!(nan.contains("not a wavesim-handoff"), "{nan}");
        let _ = std::fs::remove_dir_all(&dir);
    }
}
