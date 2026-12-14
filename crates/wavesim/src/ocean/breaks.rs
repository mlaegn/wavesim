//! Where a swell breaks and how: the break line of a run, the breaker type on each row, and how
//! much of the swell the shore sends back.

use std::path::PathBuf;

use wavecore::{G, linear_wave};

use super::plan::RunOptions;
use crate::{Error, setup};

/// Where an earlier run broke: each row's break point, the tallest wave before the shore
/// (`break_line` in its `run.json`), as `(y, x)` in metres in the bed file's frame, in order
/// of `y`. Rows where it found none are left out.
#[derive(Clone, Debug, PartialEq)]
pub struct BreakLine {
    pub points: Vec<(f64, f64)>,
    /// The earlier run's row spacing: a row of another grid takes the nearest point within
    /// one and a half of these, and has no break point otherwise.
    pub spacing: f64,
    /// The run it came from, for the record.
    pub from: PathBuf,
}

impl BreakLine {
    /// The break line of the run in `dir`, which must have had the same swell and tide as
    /// `opts` and neither the breaking viscosity (its tallest point can jump to a reflection
    /// offshore) nor a break line of its own.
    pub fn from_run(dir: &std::path::Path, opts: &RunOptions) -> Result<Self, Error> {
        let header = waveio::RunHeader::read(dir)?;
        let w = &header.waves;
        let number = |key: &str| w.get(key).and_then(serde_json::Value::as_f64);
        let wrong = |what: String| {
            setup(format!(
                "the break line in {} cannot be used: {what}",
                dir.display()
            ))
        };
        for (key, want) in [
            ("wave_height_m", opts.height),
            ("wave_period_s", opts.period),
            ("tide_m", opts.tide),
        ] {
            match number(key) {
                Some(v) if (v - want).abs() < 1e-9 => {}
                v => return Err(wrong(format!("its {key} is {v:?}, this run's is {want}"))),
            }
        }
        let flag = |key: &str| w.get(key).and_then(serde_json::Value::as_bool) == Some(true);
        if flag("breaking_viscosity") {
            return Err(wrong("it ran with the breaking viscosity".into()));
        }
        if w.get("shallow_inside_from").is_some_and(|v| !v.is_null()) {
            return Err(wrong("it ran with a break line of its own".into()));
        }
        let x0 =
            number("cropped_offshore_m").ok_or_else(|| wrong("no cropped_offshore_m".into()))?;
        let rows = w
            .get("break_line")
            .and_then(serde_json::Value::as_array)
            .ok_or_else(|| wrong("it has no break_line".into()))?;
        let points: Vec<(f64, f64)> = rows
            .iter()
            .enumerate()
            .filter_map(|(j, p)| {
                let x = p.get("x_m")?.as_f64()?;
                Some(((j as f64 + 0.5) * header.dy, x0 + x))
            })
            .collect();
        if points.is_empty() {
            return Err(wrong("no row of it broke".into()));
        }
        Ok(Self {
            points,
            spacing: header.dy,
            from: dir.to_path_buf(),
        })
    }

    /// The break point's `x` for the row at `y`, if the line has one within reach.
    fn x_at(&self, y: f64) -> Option<f64> {
        let k = self.points.partition_point(|&(py, _)| py < y);
        [k.checked_sub(1), Some(k)]
            .into_iter()
            .flatten()
            .filter_map(|k| self.points.get(k))
            .min_by(|a, b| (a.0 - y).abs().total_cmp(&(b.0 - y).abs()))
            .filter(|p| (p.0 - y).abs() <= 1.5 * self.spacing)
            .map(|p| p.1)
    }

    /// For each interior cell of a grid whose first column starts `x0` metres into the bed
    /// file: is it at or shoreward of its row's break point.
    pub(crate) fn shoreward(&self, grid: &wavecore::Grid, x0: f64) -> Vec<bool> {
        let mut cells = Vec::with_capacity(grid.nx * grid.ny);
        for j in 0..grid.ny {
            let xb = self.x_at((j as f64 + 0.5) * grid.dy);
            for i in 0..grid.nx {
                let x = x0 + (i as f64 + 0.5) * grid.dx;
                cells.push(xb.is_some_and(|xb| x >= xb - 1e-6));
            }
        }
        cells
    }
}

/// Heights within this fraction of a row's tallest count as a tie, and the break line takes the
/// shoreward one. On six rows of the Coxos run and four of Pipeline's 3.5 m, 16 s one, a hump
/// 300 to 450 m further out, in 10 to 12 m of water, was 1 to 2% taller than the wave where it
/// then broke.
pub const NEAR_PEAK: f64 = 0.03;

/// Where the waves break along each row of a grid of `nx` by `ny` cells: the cell where the
/// per-wave height is greatest, between column `from` and the shore, in water at least 0.3 m
/// deep at still-water level `tide` (`bed` in metres above mean sea level), or the shoreward-most
/// cell within [`NEAR_PEAK`] of it. That is the break point as laboratories define it, and on
/// Ting & Kirby's beach it is where the model's wave is tallest within 0.4 m of where the
/// laboratory saw it break, whatever the cell size. `None` for a row with no such water.
pub fn break_line(
    height: &[f64],
    bed: &[f32],
    nx: usize,
    ny: usize,
    from: usize,
    tide: f64,
) -> Vec<Option<usize>> {
    (0..ny)
        .map(|j| {
            let row = &bed[j * nx..(j + 1) * nx];
            let h = &height[j * nx..(j + 1) * nx];
            let shore = shoreline(row, from, tide);
            let wet = || (from..shore).filter(|&i| tide - f64::from(row[i]) >= 0.3);
            let tallest = wet().map(|i| h[i]).max_by(f64::total_cmp)?;
            wet().rfind(|&i| h[i] >= (1.0 - NEAR_PEAK) * tallest)
        })
        .collect()
}

/// The first column from `from` on whose bed is at or above still-water level `tide`, or the
/// row's length if there is none.
fn shoreline(row: &[f32], from: usize, tide: f64) -> usize {
    (from..row.len())
        .find(|&i| f64::from(row[i]) >= tide)
        .unwrap_or(row.len())
}

/// How a wave breaks, from the surf-similarity number at breaking (Battjes 1974): spilling (the
/// crest tumbles down the face, mellow) below 0.4, plunging (the lip throws forward and makes a
/// tube, heavy) from 0.4 to 2.0, surging (the wave rides up without breaking, then collapses)
/// above. A rule of thumb from laboratory beaches, not a computed shape.
#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize)]
#[serde(rename_all = "lowercase")]
pub enum Breaker {
    Spilling,
    Plunging,
    Surging,
}

impl Breaker {
    pub fn from_surf_similarity(xi: f64) -> Self {
        if xi < 0.4 {
            Self::Spilling
        } else if xi < 2.0 {
            Self::Plunging
        } else {
            Self::Surging
        }
    }
}

/// Battjes' surf-similarity number at breaking: the bed slope over the square root of the
/// wave's steepness, its height at breaking over the deep-water wavelength `g T^2 / 2 pi`.
pub fn surf_similarity(slope: f64, height: f64, period: f64) -> f64 {
    let deep_wavelength = G * period * period / std::f64::consts::TAU;
    slope / (height / deep_wavelength).sqrt()
}

/// Where and how the waves break on one row.
#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize)]
pub struct BreakPoint {
    #[serde(skip)]
    pub column: usize,
    /// Metres along x of the run's grid.
    pub x_m: f64,
    /// Still-water depth there.
    pub depth_m: f64,
    /// Crest-to-trough height there, per wave.
    pub height_m: f64,
    /// The bed's mean rise per metre over the half wavelength seaward of the break point (a long
    /// wave's, `T sqrt(g h)`, at the breaking depth): the slope the breaking wave meets.
    pub slope: f64,
    pub surf_similarity: f64,
    /// Battjes' type from `surf_similarity`. It assumes the wave breaks where it is tallest, so
    /// on a `shore_break` row it says little.
    pub breaker: Breaker,
    /// The reflected swell's amplitude over the incident one, over the wavelength seaward of the
    /// break point ([`reflection`]); `None` for a run without the first harmonic, or where that
    /// stretch is too short or too shallow to fit. Where it is large the height includes the
    /// reflected wave: on an antinode, up to `1 + reflection` times the incident one.
    pub reflection: Option<f64>,
    /// The shoreline is less than half a wavelength (the model's, at the breaking depth) beyond
    /// the break point: the wave breaks onto the shore, not over a reef or a bar in front of it.
    /// 68 of the 200 rows of the Coxos run against the rocks (48 at low tide), none of Pipeline's
    /// 2.5 and 3.5 m swells.
    pub shore_break: bool,
}

/// [`break_line`], with how each row's waves break: a grid of cells `dx` metres along x and a
/// swell of period `period`, and, if the run recorded it, the swell's first harmonic per cell
/// (from [`FirstHarmonic::amplitudes`]) for the [`reflection`]. A row whose bed falls towards the
/// shore where it breaks gets a slope of zero, and spills.
#[allow(clippy::too_many_arguments)]
pub fn break_points(
    height: &[f64],
    bed: &[f32],
    nx: usize,
    ny: usize,
    dx: f64,
    from: usize,
    tide: f64,
    period: f64,
    harmonic: Option<&[(f64, f64)]>,
) -> Vec<Option<BreakPoint>> {
    let omega = std::f64::consts::TAU / period;
    break_line(height, bed, nx, ny, from, tide)
        .into_iter()
        .enumerate()
        .map(|(j, cell)| {
            let i = cell?;
            let row = &bed[j * nx..(j + 1) * nx];
            let depth = tide - f64::from(row[i]);
            let back =
                ((0.5 * period * (G * depth).sqrt() / dx).round() as usize).clamp(1, i.max(1));
            let slope = (f64::from(row[i]) - f64::from(row[i - back.min(i)])) / (back as f64 * dx);
            let slope = slope.max(0.0);
            let h = height[j * nx + i];
            let xi = surf_similarity(slope, h, period);
            // The model's wavelength there; a break too deep for it to carry the swell (not one
            // a run makes) takes the deep-water one.
            let wavelength = if omega * omega * depth / G < 3.0 {
                std::f64::consts::TAU / linear_wave(omega, depth, true).k
            } else {
                G * period * period / std::f64::consts::TAU
            };
            let shore = shoreline(row, i, tide);
            let reflection = harmonic.and_then(|a| {
                let start = i
                    .saturating_sub((wavelength / dx).round() as usize)
                    .max(from);
                let depths: Vec<f64> = row[start..i].iter().map(|&b| tide - f64::from(b)).collect();
                reflection(&a[j * nx + start..j * nx + i], &depths, dx, period)
            });
            Some(BreakPoint {
                column: i,
                x_m: (i as f64 + 0.5) * dx,
                depth_m: depth,
                height_m: h,
                slope,
                surf_similarity: xi,
                breaker: Breaker::from_surf_similarity(xi),
                reflection,
                shore_break: shore < nx && ((shore - i) as f64) * dx < 0.5 * wavelength,
            })
        })
        .collect()
}

/// The swell's first harmonic in every cell: the least-squares fit of
/// `eta = m + a cos(w t) + b sin(w t)` over the samples given, weighted by the time each stands
/// for (a step's `dt`, or 1 for evenly spaced frames), as the complex amplitude `a - i b`. A wave
/// travelling along +x, `cos(w t - k x)`, then reads `exp(-i k x)`.
pub struct FirstHarmonic {
    omega: f64,
    /// Sums of `w`, `w cos`, `w sin`, `w cos^2`, `w cos sin` and `w sin^2` over the samples.
    moments: [f64; 6],
    /// Sums of `w eta`, `w eta cos` and `w eta sin`, per cell.
    sums: Vec<[f64; 3]>,
}

impl FirstHarmonic {
    pub fn new(period: f64, cells: usize) -> Self {
        Self {
            omega: std::f64::consts::TAU / period,
            moments: [0.0; 6],
            sums: vec![[0.0; 3]; cells],
        }
    }

    /// Start a sample at time `t` of weight `w`; pass what it returns to [`FirstHarmonic::add`]
    /// for each cell.
    pub fn weights(&mut self, t: f64, w: f64) -> [f64; 3] {
        let (s, c) = (self.omega * t).sin_cos();
        for (m, v) in self
            .moments
            .iter_mut()
            .zip([1.0, c, s, c * c, c * s, s * s])
        {
            *m += w * v;
        }
        [w, w * c, w * s]
    }

    pub fn add(&mut self, cell: usize, eta: f64, weights: [f64; 3]) {
        for (sum, w) in self.sums[cell].iter_mut().zip(weights) {
            *sum += w * eta;
        }
    }

    /// `(a, -b)` per cell, or `None` if the samples cannot separate a mean, a cosine and a sine
    /// (less than about half a period of them).
    pub fn amplitudes(&self) -> Option<Vec<(f64, f64)>> {
        let [s, c, n, cc, cs, ss] = self.moments;
        let m = [[s, c, n], [c, cc, cs], [n, cs, ss]];
        let cof = |r: usize, k: usize| {
            let (r1, r2) = ((r + 1) % 3, (r + 2) % 3);
            let (k1, k2) = ((k + 1) % 3, (k + 2) % 3);
            m[r1][k1] * m[r2][k2] - m[r1][k2] * m[r2][k1]
        };
        let det = (0..3).map(|k| m[0][k] * cof(0, k)).sum::<f64>();
        // The cosine and sine rows of the inverse; for whole periods `det` is `s^3 / 4`.
        if det.is_nan() || det <= 1e-3 * s * s * s / 4.0 {
            return None;
        }
        let inv = |r: usize, k: usize| cof(k, r) / det;
        Some(
            self.sums
                .iter()
                .map(|e| {
                    let row = |r: usize| (0..3).map(|k| inv(r, k) * e[k]).sum::<f64>();
                    (row(1), -row(2))
                })
                .collect(),
        )
    }
}

/// How much of the swell comes back: the amplitude of a wave travelling towards -x over that of
/// one travelling towards +x, fitted by least squares to the first harmonic `amplitude` (as
/// [`FirstHarmonic::amplitudes`] gives it) along consecutive cells `dx` apart with still-water
/// `depth`. Both waves take the model's own linear phase `integral of k dx`, and both shoal as
/// `1 / sqrt(c_g)`, as energy flux conserved along the row has them do. `None` if a cell is under
/// 0.3 m deep or too deep for the model to carry the swell, or the stretch is too short to tell
/// the two waves apart (under about a third of a wavelength).
///
/// Near the break the waves are too steep for this: a fit over 60 m around each cell of
/// Pipeline's reef raised the heights there by a third. A wavelength seaward of the break point,
/// where they are still smooth, it gives 0.26 (median) against the rocks at Coxos and 0.06 to
/// 0.10 at Pipeline.
pub fn reflection(amplitude: &[(f64, f64)], depth: &[f64], dx: f64, period: f64) -> Option<f64> {
    let omega = std::f64::consts::TAU / period;
    if amplitude.len() != depth.len() || depth.is_empty() {
        return None;
    }
    let mut phase = 0.0;
    // Sums of |u|^2 (= |v|^2), conj(u) v, conj(u) A and conj(v) A, where u = s exp(-i phase)
    // is the incident wave's shape and v = s exp(i phase) the reflected one's.
    let (mut uu, mut uv, mut ua, mut va) = (0.0, (0.0, 0.0), (0.0, 0.0), (0.0, 0.0));
    for (&(re, im), &h) in amplitude.iter().zip(depth) {
        if h.is_nan() || h < 0.3 || omega * omega * h / G >= 3.0 {
            return None;
        }
        let wave = linear_wave(omega, h, true);
        let mid = phase + 0.5 * wave.k * dx;
        phase += wave.k * dx;
        let s2 = 1.0 / wave.group_speed;
        let s = s2.sqrt();
        let (sin, cos) = mid.sin_cos();
        uu += s2;
        uv = (uv.0 + s2 * (2.0 * mid).cos(), uv.1 + s2 * (2.0 * mid).sin());
        // conj(u) A = s exp(i phase) A, conj(v) A = s exp(-i phase) A.
        ua = (
            ua.0 + s * (cos * re - sin * im),
            ua.1 + s * (cos * im + sin * re),
        );
        va = (
            va.0 + s * (cos * re + sin * im),
            va.1 + s * (cos * im - sin * re),
        );
    }
    // [uu uv; conj(uv) uu] [incident; reflected] = [ua; va].
    let det = uu * uu - (uv.0 * uv.0 + uv.1 * uv.1);
    // Three-quarters for a third of a wavelength, near 1 for half of one or more.
    if det.is_nan() || det <= 0.75 * uu * uu {
        return None;
    }
    let mul = |a: (f64, f64), b: (f64, f64)| (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0);
    let (uv_va, conj_uv_ua) = (mul(uv, va), mul((uv.0, -uv.1), ua));
    let incident = (uu * ua.0 - uv_va.0, uu * ua.1 - uv_va.1);
    let reflected = (uu * va.0 - conj_uv_ua.0, uu * va.1 - conj_uv_ua.1);
    let size = |z: (f64, f64)| z.0.hypot(z.1);
    (size(incident) > 0.0).then(|| size(reflected) / size(incident))
}

/// The first harmonic a finished run recorded at every step, or, for a run from before it did,
/// one fitted to its frames over the statistics' window (a 13 s swell in frames 2 s apart is
/// sampled six or seven times a period, enough for its first harmonic).
fn run_harmonic(run: &waveio::Run, period: f64) -> Option<Vec<(f64, f64)>> {
    if let (Some(re), Some(im)) = (run.stat("harmonic_re"), run.stat("harmonic_im")) {
        return Some(
            re.iter()
                .zip(im)
                .map(|(&a, &b)| (f64::from(a), f64::from(b)))
                .collect(),
        );
    }
    let window = run.header.stats.as_ref()?;
    let mut harmonic = FirstHarmonic::new(period, run.header.nx * run.header.ny);
    for (k, &t) in run.header.times.iter().enumerate() {
        if t >= window.from_s - 1e-9 && t <= window.to_s + 1e-9 {
            let weights = harmonic.weights(t, 1.0);
            for (n, &eta) in run.frame(k).iter().enumerate() {
                harmonic.add(n, f64::from(eta), weights);
            }
        }
    }
    harmonic.amplitudes()
}

/// Work out a finished run's break line and breaker types again from what it saved, write them
/// into its `run.json`, and return them. Nothing is simulated: it reads the statistics, so it
/// takes a moment, and it brings a run written before the types existed up to date.
pub fn update_breaks(dir: &std::path::Path) -> Result<Vec<Option<BreakPoint>>, Error> {
    let mut out = waveio::Run::read(dir)?;
    let h = &out.header;
    let height: Vec<f64> = out
        .stat("wave_height")
        .ok_or_else(|| setup("this run has no wave height per wave: run it again"))?
        .iter()
        .map(|&v| f64::from(v))
        .collect();
    let path = dir.join(&h.bed);
    let bytes = std::fs::read(&path).map_err(|source| waveio::Error::Io {
        path: path.clone(),
        source,
    })?;
    let bed: Vec<f32> = bytes
        .as_chunks::<4>()
        .0
        .iter()
        .map(|b| f32::from_le_bytes(*b))
        .collect();
    if bed.len() != h.nx * h.ny {
        return Err(setup(format!(
            "{}: {} values, the run is {} by {}",
            path.display(),
            bed.len(),
            h.nx,
            h.ny
        )));
    }
    let number = |key: &str| h.waves.get(key).and_then(|v| v.as_f64());
    let tide = number("tide_m").unwrap_or(0.0);
    let period = number("wave_period_s").ok_or_else(|| setup("run.json has no wave period"))?;
    // Past the fine grid's relaxation zone, or past the wave-maker's own bump.
    let from = match number("zone_offshore_cells") {
        Some(z) => z as usize,
        None => (number("near_field_end_m").unwrap_or(0.0) / h.dx).ceil() as usize,
    };
    let harmonic = run_harmonic(&out, period);
    let points = break_points(
        &height,
        &bed,
        h.nx,
        h.ny,
        h.dx,
        from,
        tide,
        period,
        harmonic.as_deref(),
    );
    out.header.waves["break_line"] = serde_json::json!(points);
    let path = dir.join("run.json");
    let text = serde_json::to_string_pretty(&out.header).map_err(|source| waveio::Error::Json {
        path: path.clone(),
        source,
    })?;
    std::fs::write(&path, text + "\n").map_err(|source| waveio::Error::Io {
        path: path.clone(),
        source,
    })?;
    Ok(points)
}

#[cfg(test)]
pub(crate) mod tests {
    use super::super::plan::tests::plain_options;
    use super::*;

    /// A break line on 2 m rows, the first two rows at x = 110 m and the next at 104 m, and
    /// nothing beyond y = 6 m.
    pub(crate) fn line() -> BreakLine {
        BreakLine {
            points: vec![(1.0, 110.0), (3.0, 110.0), (5.0, 104.0)],
            spacing: 2.0,
            from: PathBuf::from("earlier"),
        }
    }

    #[test]
    fn a_break_line_holds_each_row_from_its_break_point_shoreward_in_the_bed_files_frame() {
        // The fine grid of the earlier run: 2 m cells from x = 100 m, rows 2 m apart.
        let fine = wavecore::Grid::new(8, 4, 2.0, 2.0);
        let cells = line().shoreward(&fine, 100.0);
        let row = |j: usize| -> String {
            cells[j * 8..(j + 1) * 8]
                .iter()
                .map(|&c| if c { '#' } else { '.' })
                .collect()
        };
        // Cell centres at 101, 103, ..., 115 m: held from 111, the first at or beyond 110.
        assert_eq!(row(0), ".....###");
        assert_eq!(row(1), ".....###");
        assert_eq!(row(2), "..######");
        // y = 7 m is within 1.5 rows of the last point (5 m) and takes it.
        assert_eq!(row(3), "..######");
        // A coarse grid's rows, 4 m apart from y = 0, sit between the fine rows and take the
        // nearer; one that starts further out still holds from the same place.
        let coarse = wavecore::Grid::new(6, 3, 4.0, 4.0);
        let cells = line().shoreward(&coarse, 92.0);
        assert_eq!(&cells[0..6], &[false, false, false, false, true, true]);
        // y = 10 m is 5 m from the last point, more than 1.5 rows: not held at all.
        assert!(cells[12..18].iter().all(|&c| !c));
    }

    #[test]
    fn a_break_point_on_a_cell_centre_holds_that_cell() {
        let grid = wavecore::Grid::new(4, 1, 2.0, 2.0);
        let line = BreakLine {
            points: vec![(1.0, 5.0)],
            spacing: 2.0,
            from: PathBuf::new(),
        };
        assert_eq!(line.shoreward(&grid, 0.0), vec![false, false, true, true]);
    }

    /// A run folder with only a `run.json` whose `waves` are these.
    fn run_with(dir: &std::path::Path, waves: serde_json::Value) {
        std::fs::create_dir_all(dir).unwrap();
        let header = serde_json::json!({
            "format": "wavesim-run", "version": 1, "name": "earlier",
            "nx": 8, "ny": 3, "dx": 2.0, "dy": 2.0,
            "bed": "bed.f32", "frames": "frames.f32", "fields": ["eta"],
            "dtype": "float32", "layout": "row-major", "frame_count": 0, "times": [],
            "frame": {"crs": "", "origin_easting": 0.0, "origin_northing": 0.0, "x_bearing_deg": 0.0},
            "waves": waves,
        });
        std::fs::write(dir.join("run.json"), header.to_string()).unwrap();
    }

    #[test]
    fn a_break_line_is_read_from_a_run_of_the_same_swell_without_a_fix() {
        let dir =
            std::env::temp_dir().join(format!("wavesim-unit-breakline-{}", std::process::id()));
        let waves = |extra: serde_json::Value| {
            let mut w = serde_json::json!({
                "wave_height_m": 2.0, "wave_period_s": 13.0, "tide_m": 0.0,
                "cropped_offshore_m": 100.0, "breaking_viscosity": false,
                "break_line": [{"x_m": 9.0}, null, {"x_m": 5.0}],
            });
            for (k, v) in extra.as_object().unwrap() {
                w[k] = v.clone();
            }
            w
        };
        let opts = plain_options();

        run_with(&dir, waves(serde_json::json!({})));
        let line = BreakLine::from_run(&dir, &opts).unwrap();
        // Rows 0 and 2 broke, 9 m and 5 m into a crop starting 100 m into the bed file.
        assert_eq!(line.points, vec![(1.0, 109.0), (5.0, 105.0)]);
        assert_eq!(line.spacing, 2.0);

        for bad in [
            serde_json::json!({"wave_period_s": 14.0}),
            serde_json::json!({"tide_m": -1.2}),
            serde_json::json!({"breaking_viscosity": true}),
            serde_json::json!({"shallow_inside_from": "older"}),
            serde_json::json!({"break_line": [null, null, null]}),
        ] {
            run_with(&dir, waves(bad.clone()));
            assert!(BreakLine::from_run(&dir, &opts).is_err(), "{bad}");
        }
        let _ = std::fs::remove_dir_all(&dir);
    }
}
