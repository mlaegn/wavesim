//! A wave of a swell breaking over a real line of seabed, for `wavesim slice`: the line's file, and
//! the water the slice starts from.

use std::path::PathBuf;

use waveslice::Tank;

use super::handoff::{Saved, swell};
use crate::Error;
use crate::slice::{G, Start};

/// The period of a swell brought in along a line alone when none is given, s.
pub const LINE_PERIOD: f64 = 14.0;

/// The period a slice on a real line works with: the run's for a saved wave (the period chosen
/// on the command line must agree with it), or the one chosen, or [`LINE_PERIOD`].
fn slice_period(saved: Option<&Saved>, chosen: Option<f64>) -> Result<f64, Error> {
    let Some(s) = saved else {
        return Ok(chosen.unwrap_or(LINE_PERIOD));
    };
    match (s.period, chosen) {
        (Some(run), Some(asked)) if (run - asked).abs() > 1e-9 => Err(Error::Setup(format!(
            "the saved wave is from a {run} s swell, not {asked} s; leave out --period, or give \
             the run's"
        ))),
        (Some(run), _) => Ok(run),
        (None, Some(asked)) => Ok(asked),
        (None, None) => Err(Error::Setup(
            "the saved wave does not say its swell's period, and there is no run.json beside it \
             that does; give --period"
                .into(),
        )),
    }
}

/// A `wavesim-line` file, as `tools/fetch_line.py` writes it.
#[derive(serde::Deserialize)]
struct LineFile {
    name: String,
    x: Vec<f64>,
    z: Vec<Option<f64>>,
    z_bed: Vec<f64>,
}

impl LineFile {
    /// At least two points, one `z` and one `z_bed` for each, along an increasing `x`: what the
    /// slice's interpolation assumes, which would otherwise panic or read the wrong points.
    fn check(&self) -> Result<(), String> {
        let n = self.x.len();
        if n < 2 {
            return Err(format!("{n} points, a line needs at least two"));
        }
        if self.z.len() != n || self.z_bed.len() != n {
            return Err(format!(
                "{n} x, {} z and {} z_bed: one of each per point",
                self.z.len(),
                self.z_bed.len()
            ));
        }
        if !self.x.windows(2).all(|w| w[1] > w[0]) {
            return Err("x must increase from point to point".into());
        }
        Ok(())
    }
}

/// Where the wave on a real line comes from.
pub enum Source {
    /// A 2D run's saved wave: the sea as the reef shapes it, refraction and all.
    Run(PathBuf),
    /// A swell brought in along the line alone by the main model, handed over at this depth.
    /// The line cannot spread energy sideways: on the Pipeline line at y = 511.5 m the crest
    /// it hands over at 9 m is three times as high as the 2D run's there.
    Line(f64),
}

impl Source {
    /// The wave saved in `file` if there is one, or else a swell along the line alone handed over
    /// at `depth`.
    pub fn choose(file: Option<PathBuf>, depth: Option<f64>) -> Result<Self, Error> {
        match (file, depth) {
            (Some(file), _) => Ok(Source::Run(file)),
            (None, Some(depth)) => Ok(Source::Line(depth)),
            (None, None) => Err(Error::Setup(
                "a real line needs --handoff-file (a wave saved by `wavesim run \
                 --handoff-y`) or --handoff-depth (a swell brought in along the line \
                 alone)"
                    .into(),
            )),
        }
    }
}

/// The slice solver's tank for one wave of a swell on a real line: the main model brings the
/// swell in along the whole line (the fine data where it has any, the bed file's where not)
/// until a crest passes the last point `depth` deep, and that one wave is handed over (see
/// `Approach::single_wave`) to a slice from a little behind it to a wall where
/// the water is half a metre deep, or two wavelengths ahead if that is nearer.
///
/// `height` is the swell's at the wave-maker and `period` its period: for a swell along the line
/// alone [`LINE_PERIOD`] if `None`, for a saved wave the run's own, which it must match if given.
pub fn start(
    path: &std::path::Path,
    source: Source,
    height: f64,
    period: Option<f64>,
    finest: f64,
) -> Result<Start, Error> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| Error::Setup(format!("{}: {e}", path.display())))?;
    let line: LineFile = serde_json::from_str(&text)
        .map_err(|e| Error::Setup(format!("{}: not a wavesim-line: {e}", path.display())))?;
    if let Err(why) = line.check() {
        return Err(Error::Setup(format!(
            "{}: not a wavesim-line: {why}",
            path.display()
        )));
    }
    // A 2D run's saved wave, first: its surface and bed are relative to still water at the run's
    // tide, so the line, relative to mean sea level, is lowered by that tide to sit under it.
    let saved = match &source {
        Source::Run(file) => Some(Saved::read(file)?),
        Source::Line(_) => None,
    };
    let tide = saved.as_ref().map_or(0.0, |s| s.tide);
    let period = slice_period(saved.as_ref(), period)?;
    let points: Vec<(f64, f64)> = line
        .x
        .iter()
        .zip(line.z.iter().zip(&line.z_bed))
        .map(|(&x, (z, &bed))| (x, z.unwrap_or(bed) - tide))
        .collect();
    let still = |x: f64| -> f64 {
        let k = points
            .partition_point(|p| p.0 <= x)
            .clamp(1, points.len() - 1);
        let (a, b) = (points[k - 1], points[k]);
        -(a.1 + (b.1 - a.1) * ((x - a.0) / (b.0 - a.0)).clamp(0.0, 1.0))
    };
    // The main model's cells: 2 m is about 60 to a wavelength of a 14 s swell on the reef.
    let cell = 2.0;
    let (approach, depth, from, swell_height) = match (&source, saved) {
        (Source::Run(file), Some(s)) => {
            if let Some(x) = s.broke_seaward_at {
                return Err(Error::Setup(format!(
                    "the 2D run's waves broke at x = {x:.0} m, seaward of where this one was saved \
                     (crest at {:.0} m), so it had already broken once: a slice would start from \
                     a broken wave",
                    s.approach.crest
                )));
            }
            (s.approach, s.depth, file.display().to_string(), s.height)
        }
        (Source::Line(depth), _) => (
            swell(&points, cell, height, period, *depth)?,
            *depth,
            "the line alone".to_string(),
            Some(height),
        ),
        (Source::Run(_), None) => unreachable!("a saved wave was read above"),
    };
    let eta_ratio = approach.eta_ratio(&still);
    // A 2D run's wave must be handed over before the run's breaking switch has begun to act on
    // its crest, which it does once the crest is 0.30 of the total depth beneath it: past that
    // the run has turned its dispersion down, and the slice would start from a wave already
    // part broken. On Pipeline at y = 421.5 m a 2.5 m, 16 s swell handed over with its crest
    // at 0.37 closed a tube 2.6 m tall, four times the tube from a hand-off 1 m deeper.
    // (A swell brought in along the line alone has the switch off, so it is not refused.)
    let onset = wavecore::Breaking::default().eta_ratio.0;
    if matches!(source, Source::Run(_)) && eta_ratio / (1.0 + eta_ratio) > onset {
        return Err(Error::Setup(format!(
            "the saved crest is {:.2} of the total depth beneath it, past the {onset:.2} where \
             the 2D run's breaking switch starts to act, so the wave was already part broken \
             when saved; hand off at a deeper --handoff-depth",
            eta_ratio / (1.0 + eta_ratio)
        )));
    }
    let omega = std::f64::consts::TAU / period;
    let wavelength =
        std::f64::consts::TAU / wavecore::linear_wave(omega, still(approach.crest), true).k;
    let taper = 0.15 * wavelength;
    let (wave, behind, ahead) = approach.single_wave(wavelength, taper);
    let start = behind - taper - 10.0;
    // The saved line must reach back past the trough behind the wave and its taper: a 2D run
    // saves only its fine grid, and a hand-off point too close to where that starts leaves the
    // trough outside it, where the lowest point found would only be the edge of the data.
    let first = wave.x[0];
    let spacing = wave.x[1] - wave.x[0];
    if start < first || behind - first < 2.0 * spacing {
        return Err(Error::Setup(format!(
            "the saved line starts at x = {first:.0} m, but the slice must begin at {start:.0} m to \
             hold the trough behind the wave (at {behind:.0} m) and its taper; hand off further \
             shoreward (a shallower --handoff-depth), or on a line whose hand-off point lies \
             deeper inside the run's fine grid"
        )));
    }
    // The wall at the shallow end: where the water is half a metre deep, or two wavelengths
    // ahead of the handed crest if that is nearer. Every metre of shallow water costs nodes at
    // the finest spacing, but one wavelength was too short: on the Pipeline line at y = 511.5 m
    // the wave broke on the edge of the reef flat and its lip landed 2 m from a wall there. A
    // lip that lands near the wall anyway is reported as shaped by it.
    let shallow = points
        .iter()
        .find(|p| p.0 > approach.crest && -p.1 < 0.5)
        .map(|p| p.0)
        .ok_or_else(|| Error::Setup("the line never reaches water shallower than 0.5 m".into()))?;
    let wall = shallow.min(approach.crest + 2.0 * wavelength);
    let raw: Vec<(f64, f64)> = std::iter::once((start, still(start)))
        .chain(
            points
                .iter()
                .filter(|p| p.0 > start && p.0 < wall)
                .map(|p| (p.0, -p.1)),
        )
        .chain(std::iter::once((wall, still(wall))))
        .collect();
    let cut = simplify(&raw, 0.1);
    let mut tank = Tank::shaped(
        G,
        &cut,
        finest,
        0.1 * cut[0].1,
        &|x| wave.eta_at(x),
        &|xs| wave.potential(xs, &still),
    );
    tank.time = wave.time;
    let handoff = serde_json::json!({
        "line": line.name,
        "from": from,
        "swell_height": swell_height,
        "swell_period": period,
        "tide": tide,
        "depth": depth,
        "time": wave.time,
        "crest": wave.crest,
        "crest_over_depth": eta_ratio,
        "trough_behind": behind,
        "trough_ahead": ahead,
        "wavelength": wavelength,
        "start": start,
        "cell": cell,
        "approach_steps": wave.steps,
        "bed_points": cut.len(),
    });
    // The wave is one of a swell, its height and depth the swell's and the line's, recorded with
    // the hand-off.
    let settings = serde_json::json!({
        "case": "line",
        "depth": cut[0].1,
        "wave": "swell",
        "handoff": handoff,
    });
    Ok(Start {
        tank,
        profile: cut,
        height,
        settings,
    })
}

/// The points of `p` that keep it within `tolerance` of the original (Ramer-Douglas-Peucker),
/// first and last kept: a metre-by-metre line of lidar comes down to the points that shape it.
fn simplify(p: &[(f64, f64)], tolerance: f64) -> Vec<(f64, f64)> {
    let mut keep = vec![false; p.len()];
    keep[0] = true;
    keep[p.len() - 1] = true;
    let mut spans = vec![(0, p.len() - 1)];
    while let Some((a, b)) = spans.pop() {
        let (pa, pb) = (p[a], p[b]);
        let off = |q: (f64, f64)| {
            let t = (q.0 - pa.0) / (pb.0 - pa.0);
            (q.1 - (pa.1 + t * (pb.1 - pa.1))).abs()
        };
        if let Some((k, d)) = (a + 1..b)
            .map(|k| (k, off(p[k])))
            .max_by(|x, y| x.1.total_cmp(&y.1))
            && d > tolerance
        {
            keep[k] = true;
            spans.push((a, k));
            spans.push((k, b));
        }
    }
    p.iter()
        .zip(keep)
        .filter(|(_, k)| *k)
        .map(|(q, _)| *q)
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::slice::{SliceOptions, depth_at, run_slice};

    /// What a saved wave's file says about the run it came from, what is beside it, and the
    /// period asked for on the command line.
    struct Recorded {
        tide: Option<f64>,
        period: Option<f64>,
        /// A `run.json` written beside the file, as a run's directory has.
        run_json: Option<serde_json::Value>,
        asked: Option<f64>,
    }

    /// A current file: a 16 s swell at mean sea level, no `--period`.
    const CURRENT: Recorded = Recorded {
        tide: Some(0.0),
        period: Some(16.0),
        run_json: None,
        asked: None,
    };

    /// A slice of a 16 s swell from a saved wave on a plane beach rising 1 in 40 (5 m deep at
    /// mean sea level under the crest), its crest `crest` m above the run's still water, the
    /// run's waves having broken at `broke` if they did; refused at once by a limit of no time at
    /// all if nothing refuses it first.
    fn slice_of_saved_wave(name: &str, crest: f64, broke: Option<f64>, rec: Recorded) -> String {
        let dir = std::env::temp_dir().join(format!("wavesim-slice-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let x: Vec<f64> = (0..=400).map(f64::from).collect();
        let depth = |x: f64| 10.0 - x / 40.0;
        let z: Vec<f64> = x.iter().map(|&x| -depth(x)).collect();
        let line = dir.join("line.json");
        let doc = serde_json::json!({ "name": "plane", "x": x, "z": z, "z_bed": z });
        std::fs::write(&line, doc.to_string()).unwrap();
        let wavelength = 107.0;
        let eta: Vec<f64> = x
            .iter()
            .map(|&x| crest * (std::f64::consts::TAU * (x - 200.0) / wavelength).cos())
            .collect();
        let ubar: Vec<f64> = x
            .iter()
            .zip(&eta)
            .map(|(&x, &e)| {
                if depth(x) > 0.0 {
                    (G / depth(x)).sqrt() * e
                } else {
                    0.0
                }
            })
            .collect();
        let saved = dir.join("handoff.json");
        let mut doc = serde_json::json!({
            "format": "wavesim-handoff", "depth": 5.0, "time": 300.0, "crest": 200.0,
            "x": x, "eta": eta, "ubar": ubar, "broke_seaward_at": broke,
        });
        if let Some(tide) = rec.tide {
            doc["tide_m"] = serde_json::json!(tide);
        }
        if let Some(period) = rec.period {
            doc["wave_period_s"] = serde_json::json!(period);
        }
        std::fs::write(&saved, doc.to_string()).unwrap();
        if let Some(run) = &rec.run_json {
            std::fs::write(dir.join("run.json"), run.to_string()).unwrap();
        }
        let opts = SliceOptions {
            finest: 0.6,
            frame_every: 4,
            out: dir.join("slice"),
            max_wall_seconds: Some(0.0),
        };
        let e = start(&line, Source::Run(saved), 2.5, rec.asked, 0.6)
            .and_then(|s| run_slice(s, &opts))
            .unwrap_err()
            .to_string();
        let _ = std::fs::remove_dir_all(&dir);
        e
    }

    #[test]
    fn a_wave_saved_after_the_breaking_switch_began_on_it_is_refused() {
        // 3 m over 5 m is 0.375 of the total depth; 1 m is 0.17, refused only by the time limit.
        let e = slice_of_saved_wave("broken", 3.0, None, CURRENT);
        assert!(e.contains("part broken"), "{e}");
        let e = slice_of_saved_wave("whole", 1.0, None, CURRENT);
        assert!(e.contains("more than its limit"), "{e}");
    }

    #[test]
    fn a_line_with_too_few_points_mismatched_fields_or_x_out_of_order_is_refused() {
        let line = |x: Vec<f64>, z: usize| LineFile {
            name: "test".into(),
            z: vec![None; z],
            z_bed: vec![-1.0; x.len()],
            x,
        };
        assert_eq!(line(vec![0.0, 1.0, 2.0], 3).check(), Ok(()));
        assert!(
            line(vec![0.0], 1)
                .check()
                .unwrap_err()
                .contains("at least two")
        );
        assert!(
            line(vec![0.0, 1.0], 3)
                .check()
                .unwrap_err()
                .contains("one of each")
        );
        assert!(
            line(vec![0.0, 2.0, 1.0], 3)
                .check()
                .unwrap_err()
                .contains("increase")
        );
        assert!(
            line(vec![0.0, 0.0], 2)
                .check()
                .unwrap_err()
                .contains("increase")
        );
    }

    #[test]
    fn a_wave_saved_behind_where_the_run_broke_is_refused() {
        // Low again, as a re-formed wave is, so only where the run broke tells.
        let e = slice_of_saved_wave("reformed", 1.0, Some(150.0), CURRENT);
        assert!(e.contains("already broken once"), "{e}");
    }

    #[test]
    fn a_saved_wave_goes_over_the_water_of_the_tide_it_was_saved_at() {
        // A crest 2 m up where the beach is 5 m deep at mean sea level: 0.29 of the total depth,
        // under the 0.30 where the run's switch starts. Saved at a tide 1 m below mean sea level,
        // the water there was 4 m deep and the crest 0.33 of it: part broken, and refused. Before
        // the slice read the tide it put the wave over 5 m and took it.
        let at = |tide: f64| Recorded {
            tide: Some(tide),
            ..CURRENT
        };
        let e = slice_of_saved_wave("tide0", 2.0, None, at(0.0));
        assert!(e.contains("more than its limit"), "{e}");
        let e = slice_of_saved_wave("tide-1", 2.0, None, at(-1.0));
        assert!(e.contains("is 0.33 of the total depth"), "{e}");
        // A file from before runs recorded the tide takes it from the run.json beside it...
        let older = Recorded {
            tide: None,
            period: None,
            run_json: Some(
                serde_json::json!({ "waves": { "tide_m": -1.0, "wave_period_s": 16.0 } }),
            ),
            asked: None,
        };
        let e = slice_of_saved_wave("older", 2.0, None, older);
        assert!(e.contains("is 0.33 of the total depth"), "{e}");
        // ...and with nothing to say what tide it was, it is refused.
        let unknown = Recorded {
            tide: None,
            ..CURRENT
        };
        let e = slice_of_saved_wave("unknown", 1.0, None, unknown);
        assert!(e.contains("at what tide"), "{e}");
    }

    #[test]
    fn a_saved_wave_keeps_its_own_period() {
        // The run's period stands; one asked for that differs is an error, not a quiet override.
        let e = slice_of_saved_wave(
            "period14",
            1.0,
            None,
            Recorded {
                asked: Some(14.0),
                ..CURRENT
            },
        );
        assert!(e.contains("a 16 s swell, not 14 s"), "{e}");
        let same = Recorded {
            asked: Some(16.0),
            ..CURRENT
        };
        let e = slice_of_saved_wave("period16", 1.0, None, same);
        assert!(e.contains("more than its limit"), "{e}");
        // A file that does not say, with nothing beside it, needs --period.
        let silent = Recorded {
            period: None,
            ..CURRENT
        };
        let e = slice_of_saved_wave("silent", 1.0, None, silent);
        assert!(e.contains("give --period"), "{e}");
        let told = Recorded {
            period: None,
            asked: Some(16.0),
            ..CURRENT
        };
        let e = slice_of_saved_wave("told", 1.0, None, told);
        assert!(e.contains("more than its limit"), "{e}");
    }

    #[test]
    fn a_wave_saved_at_a_tide_gets_the_tank_of_the_same_water_at_mean_sea_level() {
        // The same sea two ways: a beach saved at a tide 1 m below mean sea level, and the same
        // beach 1 m higher saved at mean sea level. The water under the wave is the same, so the
        // slice must build the same tank: bed, surface and potential, node for node.
        let tank_for = |name: &str, raise: f64, tide: f64| {
            let dir =
                std::env::temp_dir().join(format!("wavesim-slice-{name}-{}", std::process::id()));
            let _ = std::fs::remove_dir_all(&dir);
            std::fs::create_dir_all(&dir).unwrap();
            let x: Vec<f64> = (0..=400).map(f64::from).collect();
            // Still water 5 m deep under the crest at x = 200, rising 1 in 40.
            let depth = |x: f64| 10.0 - x / 40.0;
            let z: Vec<f64> = x.iter().map(|&x| -depth(x) - 1.0 + raise).collect();
            let doc = serde_json::json!({ "name": "plane", "x": x, "z": z, "z_bed": z });
            let line = dir.join("line.json");
            std::fs::write(&line, doc.to_string()).unwrap();
            let eta: Vec<f64> = x
                .iter()
                .map(|&x| (std::f64::consts::TAU * (x - 200.0) / 107.0).cos())
                .collect();
            let ubar: Vec<f64> = x
                .iter()
                .zip(&eta)
                .map(|(&x, &e)| {
                    if depth(x) > 0.0 {
                        (G / depth(x)).sqrt() * e
                    } else {
                        0.0
                    }
                })
                .collect();
            let doc = serde_json::json!({
                "format": "wavesim-handoff", "depth": 5.0, "time": 300.0, "crest": 200.0,
                "x": x, "eta": eta, "ubar": ubar, "broke_seaward_at": null,
                "tide_m": tide, "wave_period_s": 16.0, "wave_height_m": 2.5,
            });
            let saved = dir.join("handoff.json");
            std::fs::write(&saved, doc.to_string()).unwrap();
            let h = start(&line, Source::Run(saved), 2.5, None, 0.6).unwrap();
            let _ = std::fs::remove_dir_all(&dir);
            h
        };
        let low = tank_for("low-tide", 0.0, -1.0);
        let raised = tank_for("raised", 1.0, 0.0);
        let close = |a: &[(f64, f64)], b: &[(f64, f64)]| {
            a.len() == b.len()
                && a.iter()
                    .zip(b)
                    .all(|(p, q)| (p.0 - q.0).abs() < 1e-9 && (p.1 - q.1).abs() < 1e-9)
        };
        assert!(close(&low.profile, &raised.profile), "profiles differ");
        assert!(close(&low.tank.bed, &raised.tank.bed), "beds differ");
        assert!(
            close(&low.tank.surface, &raised.tank.surface),
            "surfaces differ"
        );
        assert!(
            low.tank
                .phi
                .iter()
                .zip(&raised.tank.phi)
                .all(|(a, b)| (a - b).abs() < 1e-9),
            "potentials differ"
        );
        // Under the crest the line is 6 m below mean sea level; at the run's tide, 1 m below it,
        // the slice sees the 5 m of water the run had, not 6.
        let d = depth_at(&low.profile, 200.0);
        assert!((d - 5.0).abs() < 0.1, "{d} m under the crest");
        assert_eq!(low.settings["handoff"]["tide"], serde_json::json!(-1.0));
        assert_eq!(
            low.settings["handoff"]["swell_period"],
            serde_json::json!(16.0)
        );
    }
}
