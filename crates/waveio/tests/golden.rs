//! The viewer's tests read the files this test writes, so the two sides cannot drift.
//!
//! `viewer/tests/fixtures/tiny/` is a committed run, and `tiny-packed/` the same one in version 2.
//! This test writes the same runs to a scratch directory and compares every byte. If the writer changes on purpose,
//! regenerate the fixture and commit it:
//!
//!     UPDATE_GOLDEN=1 cargo test -p waveio --test golden

use std::fs;
use std::path::{Path, PathBuf};

use waveio::{Bed, Encoding, Frame, RunWriter};

fn fixture_dir(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../viewer/tests/fixtures")
        .join(name)
}

/// A 6 x 4 bed rising 0.75 m per cell from -2 m, so the last three columns are dry,
/// with four frames of two fields (surface and breaking). Every value is a multiple of 1/16, exact in f32 on any platform.
fn write_tiny(dir: &Path, packed: bool) {
    let (nx, ny) = (6, 4);
    let elevation: Vec<f32> = (0..nx * ny)
        .map(|n| -2.0 + 0.75 * (n % nx) as f32)
        .collect();
    let mut header = Bed::header_for("tiny", nx, ny, 3.0, 2.0);
    header.description = "Synthetic fixture for the viewer's tests".into();
    header.frame = Frame {
        crs: "EPSG:32604".into(),
        origin_easting: 1000.0,
        origin_northing: 2000.0,
        x_bearing_deg: 130.0,
        note: "fixture".into(),
    };
    header.source = serde_json::json!({ "name": "Synthetic fixture", "attribution": "none" });
    let bed = Bed { header, elevation };

    let waves = serde_json::json!({
        "wave_height_m": 1.0,
        "wave_period_s": 14.0,
        "tide_m": 0.0,
        "maker_x_m": 6.0,
        "sponge_offshore_cells": 2,
        "sponge_side_cells": 1,
    });
    let mut writer = if packed {
        let fields = [
            ("eta", Encoding::Millimetres),
            ("breaking", Encoding::Share),
        ];
        RunWriter::create_packed(dir, &bed, &fields, waves).unwrap()
    } else {
        RunWriter::create(dir, &bed, &["eta", "breaking"], waves).unwrap()
    };
    for k in 0..4 {
        let eta: Vec<f32> = bed
            .elevation
            .iter()
            .enumerate()
            .map(|(n, &z)| {
                if z < 0.0 {
                    let wave = 0.125 * k as f32 + 0.0625 * (n % nx) as f32 - 0.25;
                    wave.max(z)
                } else {
                    z
                }
            })
            .collect();
        // How close to breaking each wet cell is: 0, 0.25, 0.5 or 0.75, dry cells 0.
        let breaking: Vec<f32> = bed
            .elevation
            .iter()
            .enumerate()
            .map(|(n, &z)| {
                if z < 0.0 {
                    0.25 * ((n + k) % 4) as f32
                } else {
                    0.0
                }
            })
            .collect();
        writer
            .write_frame(2.0 * k as f64, &[&eta, &breaking])
            .unwrap();
    }
    writer.finish().unwrap();
}

#[test]
fn the_runs_the_viewer_tests_read_are_what_the_writer_produces() {
    matches_the_fixture("tiny", false, ["run.json", "bed.f32", "frames.f32"]);
    matches_the_fixture("tiny-packed", true, ["run.json", "bed.bin", "frames.bin"]);
}

fn matches_the_fixture(name: &str, packed: bool, files: [&str; 3]) {
    let fixture = fixture_dir(name);
    if std::env::var_os("UPDATE_GOLDEN").is_some() {
        let _ = fs::remove_dir_all(&fixture);
        write_tiny(&fixture, packed);
        return;
    }

    let scratch = std::env::temp_dir().join(format!("waveio-golden-{name}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&scratch);
    write_tiny(&scratch, packed);
    for file in files {
        let want = fs::read(fixture.join(file)).unwrap_or_else(|e| {
            panic!("{name}/{file}: {e}; run with UPDATE_GOLDEN=1 to create it")
        });
        let got = fs::read(scratch.join(file)).unwrap();
        assert_eq!(
            got, want,
            "{file} differs from viewer/tests/fixtures/{name}; if the format change is intended, \
             regenerate with UPDATE_GOLDEN=1 cargo test -p waveio --test golden"
        );
    }
    // Only once every file matched: a failure leaves the scratch copy to compare.
    let _ = fs::remove_dir_all(&scratch);
}
