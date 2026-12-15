//! `wavesim export`: a pool run small enough for a web page, with nothing in it simulated again.

use std::fs;
use std::path::{Path, PathBuf};

use waveio::{Bed, Encoding, Run, RunWriter, averaged};

use crate::{Error, setup};

#[derive(Clone, Debug)]
pub struct ExportOptions {
    /// Average this many cells each way into one.
    pub coarsen: usize,
    /// Leave out the frames after this time, s.
    pub until: Option<f64>,
    /// `out/export/<name>` if not given.
    pub out: Option<PathBuf>,
}

/// What an export came to.
#[derive(Clone, Debug)]
pub struct Exported {
    pub header: PathBuf,
    pub nx: usize,
    pub ny: usize,
    pub frames: usize,
    /// All its files together.
    pub bytes: u64,
}

/// The largest value of each `n` by `n` block of a field `nx` cells wide.
fn largest(field: &[f32], nx: usize, n: usize) -> Vec<f32> {
    let wide = nx / n;
    let mut out = vec![f32::NEG_INFINITY; field.len() / (n * n)];
    for (k, &v) in field.iter().enumerate() {
        let to = &mut out[k / nx / n * wide + k % nx / n];
        *to = to.max(v);
    }
    out
}

/// Write the pool run in `dir` again as a version 2 run. The surface and the bed are averaged, in
/// whole millimetres. Of how close it is to breaking, in 255ths, each block keeps the most: a
/// front breaks over two or three cells, and an average would thin it out. The `pool` block goes
/// along as it is, and the statistics stay behind.
pub fn export(dir: &Path, opts: &ExportOptions) -> Result<Exported, Error> {
    let run = Run::read(dir)?;
    let h = &run.header;
    let Some(pool) = &h.pool else {
        return Err(setup(format!(
            "{} is not a pool run; only those can be exported",
            dir.display()
        )));
    };
    let n = opts.coarsen;
    if n == 0 || h.nx % n != 0 || h.ny % n != 0 {
        return Err(setup(format!(
            "{} x {} cells cannot be averaged {n} by {n}; give a --coarsen that divides both",
            h.nx, h.ny
        )));
    }
    let frames = match opts.until {
        None => h.frame_count,
        Some(t) => h.times.partition_point(|&at| at <= t),
    };
    if frames == 0 {
        return Err(setup("no frame is that early; give a later --until"));
    }
    let out = (opts.out.clone()).unwrap_or_else(|| PathBuf::from("out/export").join(&h.name));
    // Writing removes the run that is there first.
    if let (Ok(a), Ok(b)) = (dir.canonicalize(), out.canonicalize())
        && a == b
    {
        return Err(setup(
            "the export would replace the run; give another --out",
        ));
    }

    let mut header = Bed::header_for(&h.name, h.nx, h.ny, h.dx, h.dy);
    header.frame = h.frame.clone();
    header.source = h.source.clone();
    let bed = Bed {
        header,
        elevation: h.read_bed(dir)?,
    }
    .coarsen(n);
    if !h.fields.iter().any(|f| f == "breaking") {
        return Err(setup("the run has no \"breaking\" field"));
    }
    let fields = [
        ("eta", Encoding::Millimetres),
        ("breaking", Encoding::Share),
    ];
    let mut writer = RunWriter::create_packed(&out, &bed, &fields, h.waves.clone())?;
    for (k, &time) in h.times[..frames].iter().enumerate() {
        let [eta, breaking] = fields.map(|(name, _)| run.field(name, k).expect("checked above"));
        let (eta, breaking) = (averaged(eta, h.nx, n), largest(breaking, h.nx, n));
        writer.write_frame(time, &[&eta, &breaking])?;
    }
    writer.note("exported_from_cell_m", h.dx.into());
    // The numbers in `pool` are of the whole run, however little of it is here to watch.
    writer.note("run_end_s", h.times[h.frame_count - 1].into());
    writer.pool(pool.clone());
    let header = writer.finish()?;
    let bytes = ["run.json", "bed.bin", "frames.bin"]
        .iter()
        .filter_map(|f| fs::metadata(out.join(f)).ok())
        .map(|m| m.len())
        .sum();
    Ok(Exported {
        header,
        nx: bed.header.nx,
        ny: bed.header.ny,
        frames,
        bytes,
    })
}
