//! A pool's design by optimiser (`wavesim pool design`): scored as the aims say, and finding what a
//! straight reef's peel needs. Quick, on a stand-in for the pool run that peels exactly as the
//! formula says; and slow, on the pool run itself.

use std::path::{Path, PathBuf};

use wavesim::pool::metrics::{BreakPoint, Metrics, Report, Settings};
use wavesim::pool::spec::{Beach, Modules, POOL_FORMAT, Reef, Ride, Wave};
use wavesim::pool::{
    Aim, DESIGN_FORMAT, Design, Knob, PoolOptions, PoolSpec, Vary, design, run_pool, score,
    start_angle, start_delay,
};

/// A straight reef across a strip of pool, falling back from its point at `(25, 0)` at `angle`
/// degrees, 1 in 6 up to 0.5 m.
fn straight(name: &str, angle: f64, width: f64, length: f64) -> PoolSpec {
    PoolSpec {
        format: POOL_FORMAT.into(),
        version: 1,
        name: name.into(),
        description: String::new(),
        length_m: length,
        width_m: width,
        cell_m: 0.5,
        depth_m: 4.0,
        mirrored: false,
        wave: Wave { height_m: 1.2 },
        modules: Modules {
            count: 4,
            delay_s: 0.0,
            taper: 0.0,
        },
        reef: Reef {
            point_m: (25.0, 0.0),
            angle_deg: angle,
            ramps: vec![(6.0, 0.5)],
            bulges: Vec::new(),
        },
        beach: Some(Beach {
            width_m: 20.0,
            strength: 1.5,
        }),
        ride: Ride::default(),
        max_duration_s: 30.0,
        frame_interval_s: 1.0,
    }
}

fn aim(speed: (f64, f64)) -> Aim {
    Aim {
        peel_speed_ms: speed,
        length_m: 0.0,
        height_m: 0.0,
        energy_weight: 0.0,
    }
}

fn varying(name: &str, pool: &PoolSpec, vary: Vec<Vary>, aim: Aim, runs: usize) -> Design {
    let d = Design {
        format: DESIGN_FORMAT.into(),
        version: 1,
        name: name.into(),
        description: String::new(),
        pool: PathBuf::from("unused.json"),
        vary,
        aim,
        max_runs: runs,
        frame_interval_s: 5.0,
    };
    d.check(pool).unwrap();
    d
}

fn scratch(name: &str) -> PathBuf {
    std::env::temp_dir().join(format!("wavesim-design-{name}-{}", std::process::id()))
}

fn options(out: &Path, minutes: Option<f64>) -> PoolOptions {
    PoolOptions {
        out: out.to_path_buf(),
        threads: 1,
        background: false,
        max_wall_seconds: minutes.map(|m| m * 60.0),
    }
}

/// A break line of one point a row, each `peel` m/s and `height` m: what a run would report.
fn line(
    rows: usize,
    cell: f64,
    peel: impl Fn(usize) -> Option<f64>,
    height: f64,
) -> Vec<Option<BreakPoint>> {
    (0..rows)
        .map(|j| {
            Some(BreakPoint {
                x_m: 50.0,
                y_m: (j as f64 + 0.5) * cell,
                t_s: 10.0 + j as f64 * cell / 9.0,
                depth_m: 0.5,
                height_m: Some(height),
                along_m: j as f64 * cell,
                peel_speed_ms: peel(j),
                peel_angle_deg: None,
                front_speed_ms: None,
            })
        })
        .collect()
}

fn report(break_line: Vec<Option<BreakPoint>>, energy: f64) -> Report {
    Report::new(
        Settings::new(4.0, 1.2),
        Metrics {
            break_line,
            rides: Vec::new(),
            riders: 0,
        },
        Some(energy),
        None,
    )
}

/// A stand-in for the pool run: it breaks on every row, peeling exactly at `c / sin θ`, with a crest
/// 0.9 of the wave made, and a wave's energy growing as its height squared.
fn stand_in(spec: &PoolSpec, _: &PoolOptions) -> Result<Report, wavesim::Error> {
    let rows = (spec.width_m / spec.cell_m).round() as usize;
    let peel = spec.expected_peel();
    Ok(report(
        line(rows, spec.cell_m, |_| peel, 0.9 * spec.wave.height_m),
        1e6 * spec.wave.height_m.powi(2),
    ))
}

#[test]
fn a_break_that_meets_every_aim_scores_only_its_energy() {
    let a = Aim {
        peel_speed_ms: (8.0, 10.0),
        length_m: 40.0,
        height_m: 1.0,
        energy_weight: 0.1,
    };
    let s = score(&report(line(100, 0.5, |_| Some(9.0), 1.1), 2e6), &a, 1e6);
    assert_eq!((s.peel, s.height, s.length), (0.0, 0.0, 0.0), "{s:?}");
    assert!(
        (s.energy - 0.2).abs() < 1e-12 && (s.total - 0.2).abs() < 1e-12,
        "{s:?}"
    );
    assert!((s.stretch_m - 49.5).abs() < 1e-9, "{s:?}");
    assert_eq!(s.median_peel_ms, Some(9.0));
}

#[test]
fn a_break_is_scored_by_how_far_it_misses() {
    let a = Aim {
        peel_speed_ms: (8.0, 10.0),
        length_m: 40.0,
        height_m: 1.0,
        energy_weight: 0.0,
    };
    // 11.8 m/s misses the band by a fifth of its middle, on every row.
    let s = score(&report(line(100, 0.5, |_| Some(11.8), 1.1), 1e6), &a, 1e6);
    assert!((s.peel - 0.2).abs() < 1e-12, "{s:?}");
    assert_eq!((s.stretch_m, s.length), (0.0, 1.0), "{s:?}");
    // Too low by a tenth.
    let s = score(&report(line(100, 0.5, |_| Some(9.0), 0.9), 1e6), &a, 1e6);
    assert!((s.height - 0.1).abs() < 1e-12, "{s:?}");
    // Rows that break all at once miss by 1, as far as any, and cut the stretch in two.
    let s = score(
        &report(line(100, 0.5, |j| (j % 50 != 25).then_some(9.0), 1.1), 1e6),
        &a,
        1e6,
    );
    assert!((s.peel - 0.02).abs() < 1e-12, "{s:?}");
    assert!((s.stretch_m - 24.0).abs() < 1e-9, "{s:?}");
    assert!((s.length - 0.4).abs() < 1e-12, "{s:?}");
    // No break at all misses everything.
    let s = score(&report(vec![None; 10], 1e6), &a, 1e6);
    assert_eq!((s.peel, s.height, s.length), (1.0, 1.0, 1.0), "{s:?}");
}

#[test]
fn a_design_starts_from_the_angle_a_straight_reef_s_peel_needs() {
    let pool = straight("design-start", 40.0, 30.0, 170.0);
    let d = varying(
        "start",
        &pool,
        vec![Vary {
            what: Knob::ReefAngleDeg,
            from: 30.0,
            to: 65.0,
            start: None,
        }],
        aim((8.0, 10.0)),
        5,
    );
    let start = d.start(&pool)[0];
    let want = (pool.speed() / 9.0).asin().to_degrees();
    assert!((start - want).abs() < 1e-9, "{start} against {want}");
    assert_eq!(start_angle(&pool, 9.0), Some(want));
    // And the pool at that start peels at 9 m/s, as the formula has it.
    let peel = d.pool_at(&pool, &[start]).expected_peel().unwrap();
    assert!((peel - 9.0).abs() < 1e-9, "{peel}");

    // With the reef as it is, the modules' delay turns the wave instead: 12 modules, 2.5 m wide.
    let mut fired = pool.clone();
    fired.modules.count = 12;
    let d = varying(
        "start-delay",
        &fired,
        vec![Vary {
            what: Knob::ModuleDelayS,
            from: -0.4,
            to: 0.4,
            start: None,
        }],
        aim((7.0, 8.0)),
        5,
    );
    let delay = d.start(&fired)[0];
    assert_eq!(start_delay(&fired, 7.5), Some(delay));
    let peel = d.pool_at(&fired, &[delay]).expected_peel().unwrap();
    assert!(
        delay > 0.0 && (peel - 7.5).abs() < 1e-9,
        "{delay} s: {peel} m/s"
    );
}

/// With a stand-in that peels exactly as `c / sin θ` says, the design finds the angle for 9 m/s
/// from 35 degrees, and writes every try and the best pool.
#[test]
fn a_design_finds_the_angle_for_a_peel_speed() {
    let pool = straight("design-angle", 40.0, 30.0, 170.0);
    let d = varying(
        "angle",
        &pool,
        vec![Vary {
            what: Knob::ReefAngleDeg,
            from: 30.0,
            to: 65.0,
            start: Some(35.0),
        }],
        aim((9.0, 9.0)),
        40,
    );
    let out = scratch("angle");
    let mut heard = 0;
    let found = design(&d, &pool, &options(&out, None), stand_in, |_| heard += 1).unwrap();
    let best = &found.tried[found.best.unwrap()];
    let want = start_angle(&pool, 9.0).unwrap();
    eprintln!(
        "{} runs: {:.3} degrees against {want:.3}, {:?}",
        found.runs, best.values[0], found.stopped
    );
    assert!(found.converged, "{found:?}");
    assert!(
        (best.values[0] - want).abs() < 0.5,
        "{} against {want}",
        best.values[0]
    );
    assert!(found.runs <= 40 && heard == found.tried.len());
    // A version tried before is not run again.
    let ran: Vec<&Vec<f64>> = (found.tried.iter())
        .filter(|t| t.outcome == "ran")
        .map(|t| &t.values)
        .collect();
    assert_eq!(ran.len(), found.runs);
    assert!(ran.iter().enumerate().all(|(n, v)| !ran[..n].contains(v)));
    // The log and the best pool, which reads as a pool of its own.
    let log: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(out.join("design.json")).unwrap()).unwrap();
    assert_eq!(log["tried"].as_array().unwrap().len(), found.tried.len());
    assert_eq!(log["best"], found.best.unwrap());
    let kept = PoolSpec::read(&out.join("best.json")).unwrap();
    assert_eq!(kept.name, "design-angle-angle");
    assert_eq!(kept.reef.angle_deg, best.values[0]);
    assert_eq!(kept.frame_interval_s, pool.frame_interval_s);
    std::fs::remove_dir_all(&out).unwrap();
}

/// The energy counts: of the waves high enough where they break, the design keeps the lowest.
#[test]
fn a_design_keeps_the_lowest_wave_that_is_high_enough() {
    let pool = straight("design-height", 40.0, 30.0, 170.0);
    let d = varying(
        "height",
        &pool,
        vec![Vary {
            what: Knob::WaveHeightM,
            from: 1.2,
            to: 1.5,
            start: Some(1.5),
        }],
        Aim {
            peel_speed_ms: (5.0, 20.0),
            length_m: 0.0,
            height_m: 1.2,
            energy_weight: 0.1,
        },
        40,
    );
    // Not on 0.5 m cells: it would be refused below 1.2 m, and the edge of the limits is not the
    // answer.
    let mut fine = pool.clone();
    fine.cell_m = 0.25;
    let out = scratch("height");
    let found = design(&d, &fine, &options(&out, None), stand_in, |_| {}).unwrap();
    let best = &found.tried[found.best.unwrap()];
    // The crest is 0.9 of the wave made, so the lowest wave 1.2 m high where it breaks is 1.333 m.
    assert!(found.converged, "{found:?}");
    assert!(
        (best.values[0] - 1.2 / 0.9).abs() < 0.01,
        "{:?}",
        best.values
    );
    std::fs::remove_dir_all(&out).unwrap();
}

#[test]
fn a_design_that_cannot_be_run_is_refused_with_the_reason() {
    let pool = straight("design-refused", 40.0, 30.0, 170.0);
    let one = |what, from, to, start| Vary {
        what,
        from,
        to,
        start,
    };
    let base = || Design {
        format: DESIGN_FORMAT.into(),
        version: 1,
        name: "refused".into(),
        description: String::new(),
        pool: PathBuf::from("unused.json"),
        vary: vec![one(Knob::ReefAngleDeg, 30.0, 65.0, None)],
        aim: aim((8.0, 10.0)),
        max_runs: 10,
        frame_interval_s: 5.0,
    };
    let refused = |d: Design, why: &str| {
        let e = d.check(&pool).unwrap_err().to_string();
        assert!(e.contains(why), "expected \"{why}\" in: {e}");
    };
    let mut d = base();
    d.vary.push(one(Knob::ReefAngleDeg, 30.0, 40.0, None));
    refused(d, "varied twice");
    let mut d = base();
    d.vary = vec![one(Knob::ShelfM, 1.0, 0.5, None)];
    refused(d, "the lower first");
    let mut d = base();
    d.vary = vec![one(Knob::ShelfM, 0.3, 0.8, Some(1.0))];
    refused(d, "outside its limits");
    let mut d = base();
    d.aim.peel_speed_ms = (10.0, 8.0);
    refused(d, "the aim");

    // A starting pool its own checks refuse runs nothing.
    let mut d = base();
    d.vary = vec![one(Knob::WaveHeightM, 1.0, 2.0, Some(2.0))];
    let out = scratch("refused");
    let never = |_: &PoolSpec, _: &PoolOptions| -> Result<Report, wavesim::Error> {
        panic!("nothing should run")
    };
    let e = design(&d, &pool, &options(&out, None), never, |_| {})
        .unwrap_err()
        .to_string();
    assert!(e.contains("starting pool"), "{e}");
    // Nor one too long for its limit.
    let e = design(&base(), &pool, &options(&out, Some(1e-3)), never, |_| {})
        .unwrap_err()
        .to_string();
    assert!(e.contains("more than its limit"), "{e}");
    // A file that is not a design.
    std::fs::create_dir_all(&out).unwrap();
    let file = out.join("not-a-design.json");
    std::fs::write(&file, r#"{"format": "wavesim-pool", "version": 1}"#).unwrap();
    let e = Design::read(&file).unwrap_err().to_string();
    assert!(e.contains("not a wavesim-pool-design"), "{e}");
    std::fs::remove_dir_all(&out).unwrap();
}

/// On the pool run itself, a straight reef's design for a peel of 9 m/s, from 35 degrees, ends where
/// the pool run peels at 9 m/s, its median along the break within 2%.
///
/// The first bound was the angle `c / sin θ` gives, within 2 degrees. The design ended at 49.1
/// degrees, where the run's median peel was 9.03 m/s, against the formula's 52.5: the model peels
/// about 6% slower than the formula on this strip, as basin A did (step 7: 8.2 to 8.6 m/s against
/// 8.7), and 2 degrees is about 2% of the peel. That is the formula's error, not the optimiser's,
/// so the bound is now on what the optimiser was asked for, and the formula's angle is printed
/// beside it.
#[test]
#[ignore = "slow physics check: cargo test --release -- --include-ignored"]
fn a_design_on_the_pool_run_finds_a_straight_reef_s_angle() {
    let mut pool = straight("design-real", 40.0, 24.0, 130.0);
    pool.max_duration_s = 24.0;
    let d = varying(
        "real",
        &pool,
        vec![Vary {
            what: Knob::ReefAngleDeg,
            from: 35.0,
            to: 60.0,
            start: Some(35.0),
        }],
        aim((9.0, 9.0)),
        25,
    );
    let out = scratch("real");
    let opts = PoolOptions {
        threads: 4,
        ..options(&out, None)
    };
    let run = |spec: &PoolSpec, o: &PoolOptions| run_pool(spec, o, |_, _| {}).map(|s| s.report);
    let found = design(&d, &pool, &opts, run, |t| {
        eprintln!(
            "  {:2}: {:.2} degrees, score {:.4} ({}), median peel {:?}",
            t.n,
            t.values[0],
            t.total,
            t.outcome,
            t.score.and_then(|s| s.median_peel_ms)
        )
    })
    .unwrap();
    let best = &found.tried[found.best.unwrap()];
    let want = start_angle(&pool, 9.0).unwrap();
    eprintln!(
        "{} runs in {:.0} s: {:.2} degrees against {want:.2} ({:?})",
        found.runs, found.wall_seconds, best.values[0], found.stopped
    );
    let peel = best.score.and_then(|s| s.median_peel_ms).unwrap();
    eprintln!("its median peel {peel:.2} m/s; the formula's angle {want:.2} degrees");
    assert!(
        (peel / 9.0 - 1.0).abs() < 0.02,
        "{peel} m/s at {} degrees",
        best.values[0]
    );
    std::fs::remove_dir_all(&out).unwrap();
}
