use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use serde::{Deserialize, Serialize};

use crate::bed::{Bed, Frame};
use crate::error::Error;

pub const RUN_FORMAT: &str = "wavesim-run";
/// Everything in `f32`.
const RUN_VERSION: u32 = 1;
/// Each field in the encoding the header names for it.
const PACKED_VERSION: u32 = 2;

/// How the numbers of a field are stored.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Encoding {
    /// Little-endian `f32`, as everything is in a version 1 run.
    #[serde(rename = "f32-le")]
    F32,
    /// Whole millimetres in a little-endian `i16`, for metres within 32.767 of zero.
    #[serde(rename = "i16-mm")]
    Millimetres,
    /// 255ths in one byte, for a share from 0 to 1.
    #[serde(rename = "u8-unit")]
    Share,
}

impl Encoding {
    fn bytes(self) -> usize {
        match self {
            Self::F32 => 4,
            Self::Millimetres => 2,
            Self::Share => 1,
        }
    }

    /// `values` as bytes, or the first of them that does not fit.
    fn pack(self, values: &[f32]) -> Result<Vec<u8>, f32> {
        let mut bytes = Vec::with_capacity(values.len() * self.bytes());
        for &v in values {
            match self {
                Self::F32 => bytes.extend(v.to_le_bytes()),
                Self::Millimetres => {
                    let mm = (1e3 * f64::from(v)).round();
                    if mm.is_nan() || mm.abs() > f64::from(i16::MAX) {
                        return Err(v);
                    }
                    bytes.extend((mm as i16).to_le_bytes());
                }
                Self::Share => {
                    if !(0.0..=1.0).contains(&v) {
                        return Err(v);
                    }
                    bytes.push((255.0 * v).round() as u8);
                }
            }
        }
        Ok(bytes)
    }

    fn unpack(self, bytes: &[u8], to: &mut Vec<f32>) {
        match self {
            Self::F32 => to.extend(bytes.as_chunks().0.iter().map(|b| f32::from_le_bytes(*b))),
            Self::Millimetres => to.extend(
                (bytes.as_chunks().0.iter()).map(|b| f32::from(i16::from_le_bytes(*b)) / 1e3),
            ),
            Self::Share => to.extend(bytes.iter().map(|&b| f32::from(b) / 255.0)),
        }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RunHeader {
    pub format: String,
    pub version: u32,
    pub name: String,
    pub nx: usize,
    pub ny: usize,
    pub dx: f64,
    pub dy: f64,
    /// Bed elevation file in this directory, same layout as a bed file's data.
    pub bed: String,
    /// Frames file: `frame_count` frames of every field in `fields`, back to back.
    pub frames: String,
    /// Field names in storage order within one frame. `eta` is the free-surface elevation in
    /// metres above mean sea level (equal to the bed where it is dry); `breaking` is how close
    /// each cell is to breaking, from 0 (smooth) to 1 (steep or tall for its depth).
    pub fields: Vec<String>,
    /// `"f32-le"`, or `"packed"` where `encoding` says how each field is stored.
    pub dtype: String,
    /// How the bed and each field are stored, by name, in a version 2 run.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub encoding: Option<BTreeMap<String, Encoding>>,
    pub layout: String,
    pub frame_count: usize,
    /// Simulation time in seconds of each frame.
    pub times: Vec<f64>,
    pub frame: Frame,
    /// The forcing and settings the run used.
    pub waves: serde_json::Value,
    #[serde(default)]
    pub source: serde_json::Value,
    /// Statistics recorded at every step over a window of the run, if it has any.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub stats: Option<Stats>,
    /// A pool run's break line, rides and summary numbers (docs/data-format.md), if it is one.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pool: Option<serde_json::Value>,
}

/// Fields recorded at every step from `from_s` to `to_s` rather than in frames: one block of
/// `nx * ny` values per field in `file`, in `fields` order, laid out like a frame.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Stats {
    pub file: String,
    pub fields: Vec<String>,
    pub from_s: f64,
    pub to_s: f64,
}

/// The files a run writes in its directory; anything else there is left alone.
const RUN_FILES: [&str; 6] = [
    "run.json",
    "bed.f32",
    "frames.f32",
    "stats.f32",
    "bed.bin",
    "frames.bin",
];

/// Remove a run's own files from `dir`, if it has any, and nothing else. A missing directory
/// or file is not an error.
pub fn remove_run(dir: &Path) -> Result<(), Error> {
    for name in RUN_FILES {
        let path = dir.join(name);
        match fs::remove_file(&path) {
            Err(e) if e.kind() != std::io::ErrorKind::NotFound => return Err(Error::io(&path, e)),
            _ => {}
        }
    }
    Ok(())
}

/// Writes a run directory: `run.json`, the bed and the frames.
pub struct RunWriter {
    dir: PathBuf,
    header: RunHeader,
    frames: BufWriter<File>,
}

impl RunWriter {
    /// Create `dir`, copy the bed into it and open the frames file. `fields` names what each
    /// frame holds, in order (it must include `eta`); `waves` records the settings so the run
    /// can be reproduced and labelled. A run already in `dir` is removed first, so until
    /// [`finish`](Self::finish) writes `run.json` the directory has no header at all, rather
    /// than the old run's header beside the new run's frames, and no old `stats.f32`.
    pub fn create(
        dir: &Path,
        bed: &Bed,
        fields: &[&str],
        waves: serde_json::Value,
    ) -> Result<Self, Error> {
        Self::start(dir, bed, fields, waves, None)
    }

    /// As [`create`](Self::create), for a smaller version 2 run: the bed in whole millimetres, and
    /// each field in the encoding named with it.
    pub fn create_packed(
        dir: &Path,
        bed: &Bed,
        fields: &[(&str, Encoding)],
        waves: serde_json::Value,
    ) -> Result<Self, Error> {
        let names: Vec<&str> = fields.iter().map(|f| f.0).collect();
        let encoding = [("bed", Encoding::Millimetres)]
            .iter()
            .chain(fields)
            .map(|&(name, e)| (name.to_string(), e))
            .collect();
        Self::start(dir, bed, &names, waves, Some(encoding))
    }

    fn start(
        dir: &Path,
        bed: &Bed,
        fields: &[&str],
        waves: serde_json::Value,
        encoding: Option<BTreeMap<String, Encoding>>,
    ) -> Result<Self, Error> {
        if !fields.contains(&"eta") {
            return Err(Error::format(dir, "a run must have an \"eta\" field"));
        }
        fs::create_dir_all(dir).map_err(|e| Error::io(dir, e))?;
        remove_run(dir)?;
        let h = &bed.header;
        let (version, dtype, suffix) = match encoding {
            None => (RUN_VERSION, "f32-le", "f32"),
            Some(_) => (PACKED_VERSION, "packed", "bin"),
        };
        let header = RunHeader {
                format: RUN_FORMAT.into(),
                version,
                name: h.name.clone(),
                nx: h.nx,
                ny: h.ny,
                dx: h.dx,
                dy: h.dy,
                bed: format!("bed.{suffix}"),
                frames: format!("frames.{suffix}"),
                fields: fields.iter().map(|f| (*f).to_string()).collect(),
                dtype: dtype.into(),
                encoding,
                layout: "per frame: one block per field, in `fields` order; each block row-major, y outer (increasing), x inner (increasing)".into(),
                frame_count: 0,
                times: Vec::new(),
                frame: h.frame.clone(),
                waves,
                source: h.source.clone(),
                stats: None,
                pool: None,
        };
        let bed_path = dir.join(&header.bed);
        let bytes = pack(&header, "bed", &bed.elevation, &bed_path)?;
        fs::write(&bed_path, bytes).map_err(|e| Error::io(&bed_path, e))?;
        let frames_path = dir.join(&header.frames);
        let file = File::create(&frames_path).map_err(|e| Error::io(&frames_path, e))?;
        Ok(Self {
            dir: dir.into(),
            header,
            frames: BufWriter::new(file),
        })
    }

    /// Record an extra setting in the run's header, for example that it was cut short.
    pub fn note(&mut self, key: &str, value: serde_json::Value) {
        if !self.header.waves.is_object() {
            self.header.waves = serde_json::json!({});
        }
        self.header.waves[key] = value;
    }

    /// Record what a pool's wave gave its surfers, as the header's `pool` block.
    pub fn pool(&mut self, report: serde_json::Value) {
        self.header.pool = Some(report);
    }

    /// Append one frame taken at `time` seconds: one slice of `nx * ny` values per field, in
    /// the order the run was created with.
    pub fn write_frame(&mut self, time: f64, fields: &[&[f32]]) -> Result<(), Error> {
        let path = self.dir.join(&self.header.frames);
        let want = self.header.nx * self.header.ny;
        if fields.len() != self.header.fields.len() {
            return Err(Error::format(
                &path,
                format!(
                    "frame has {} fields, expected {}",
                    fields.len(),
                    self.header.fields.len()
                ),
            ));
        }
        if let Some(bad) = fields.iter().find(|f| f.len() != want) {
            return Err(Error::format(
                &path,
                format!("a field has {} values, expected {want}", bad.len()),
            ));
        }
        for (name, values) in self.header.fields.iter().zip(fields) {
            let bytes = pack(&self.header, name, values, &path)?;
            self.frames
                .write_all(&bytes)
                .map_err(|e| Error::io(&path, e))?;
        }
        self.header.times.push(time);
        self.header.frame_count += 1;
        Ok(())
    }

    /// Write `stats.f32`: one slice of `nx * ny` values per field, recorded at every step from
    /// `from` to `to` seconds.
    pub fn write_stats(
        &mut self,
        fields: &[&str],
        blocks: &[&[f32]],
        from: f64,
        to: f64,
    ) -> Result<(), Error> {
        let path = self.dir.join("stats.f32");
        let want = self.header.nx * self.header.ny;
        if fields.len() != blocks.len() || blocks.iter().any(|b| b.len() != want) {
            return Err(Error::format(
                &path,
                format!("stats must be {} blocks of {want} values", fields.len()),
            ));
        }
        let bytes: Vec<u8> = blocks
            .iter()
            .flat_map(|b| b.iter())
            .flat_map(|v| v.to_le_bytes())
            .collect();
        fs::write(&path, bytes).map_err(|e| Error::io(&path, e))?;
        self.header.stats = Some(Stats {
            file: "stats.f32".into(),
            fields: fields.iter().map(|f| (*f).to_string()).collect(),
            from_s: from,
            to_s: to,
        });
        Ok(())
    }

    /// Flush the frames and write `run.json`. Returns the path of the header.
    pub fn finish(mut self) -> Result<PathBuf, Error> {
        let frames_path = self.dir.join(&self.header.frames);
        self.frames
            .flush()
            .map_err(|e| Error::io(&frames_path, e))?;
        let path = self.dir.join("run.json");
        let text = serde_json::to_string_pretty(&self.header).map_err(|source| Error::Json {
            path: path.clone(),
            source,
        })?;
        fs::write(&path, text + "\n").map_err(|e| Error::io(&path, e))?;
        Ok(path)
    }
}

fn pack(header: &RunHeader, name: &str, values: &[f32], path: &Path) -> Result<Vec<u8>, Error> {
    (header.encoding_of(name).pack(values)).map_err(|v| {
        Error::format(
            path,
            format!("{name} has {v}, which its encoding cannot hold"),
        )
    })
}

/// A finished run read back from disk.
pub struct Run {
    pub header: RunHeader,
    /// All frames, concatenated: `frame_count * fields * nx * ny` values.
    pub data: Vec<f32>,
    /// The statistics, one block per field of `header.stats`, if the run has them.
    pub stats: Option<Vec<f32>>,
}

impl RunHeader {
    /// A run's `run.json` alone, without its frames, which can be hundreds of megabytes.
    pub fn read(dir: &Path) -> Result<Self, Error> {
        let path = dir.join("run.json");
        let text = fs::read_to_string(&path).map_err(|e| Error::io(&path, e))?;
        let header: RunHeader = serde_json::from_str(&text).map_err(|source| Error::Json {
            path: path.clone(),
            source,
        })?;
        let known = match header.version {
            RUN_VERSION => header.encoding.is_none(),
            PACKED_VERSION => header.encoding.as_ref().is_some_and(|e| {
                let mut names = header.fields.iter().map(String::as_str).chain(["bed"]);
                names.all(|n| e.contains_key(n))
            }),
            _ => false,
        };
        if header.format != RUN_FORMAT || !known {
            return Err(Error::format(&path, "not a wavesim-run version 1 or 2"));
        }
        Ok(header)
    }

    fn encoding_of(&self, name: &str) -> Encoding {
        (self.encoding.as_ref())
            .and_then(|e| e.get(name).copied())
            .unwrap_or(Encoding::F32)
    }

    /// The run's bed, read from its own copy in `dir`.
    pub fn read_bed(&self, dir: &Path) -> Result<Vec<f32>, Error> {
        let path = dir.join(&self.bed);
        let bytes = fs::read(&path).map_err(|e| Error::io(&path, e))?;
        let encoding = self.encoding_of("bed");
        let expected = self.nx * self.ny * encoding.bytes();
        if bytes.len() != expected {
            return Err(Error::format(
                &path,
                format!("{} bytes, header promises {expected}", bytes.len()),
            ));
        }
        let mut bed = Vec::with_capacity(self.nx * self.ny);
        encoding.unpack(&bytes, &mut bed);
        Ok(bed)
    }

    /// The run's statistics fields, one after another as `stats.fields` lists them, without its
    /// frames: `None` if it recorded none. [`Run::stat`] reads one of a run read whole.
    pub fn read_stats(&self, dir: &Path) -> Result<Option<Vec<f32>>, Error> {
        let Some(st) = &self.stats else {
            return Ok(None);
        };
        let p = dir.join(&st.file);
        let bytes = fs::read(&p).map_err(|e| Error::io(&p, e))?;
        let expected = st.fields.len() * self.nx * self.ny * 4;
        if bytes.len() != expected {
            return Err(Error::format(
                &p,
                format!("{} bytes, header promises {expected}", bytes.len()),
            ));
        }
        let mut stats = Vec::with_capacity(st.fields.len() * self.nx * self.ny);
        Encoding::F32.unpack(&bytes, &mut stats);
        Ok(Some(stats))
    }
}

impl Run {
    pub fn read(dir: &Path) -> Result<Self, Error> {
        let header = RunHeader::read(dir)?;
        let frames_path = dir.join(&header.frames);
        let bytes = fs::read(&frames_path).map_err(|e| Error::io(&frames_path, e))?;
        let cells = header.nx * header.ny;
        let encodings: Vec<Encoding> = (header.fields.iter())
            .map(|f| header.encoding_of(f))
            .collect();
        let per_cell: usize = encodings.iter().map(|e| e.bytes()).sum();
        let expected = header.frame_count * cells * per_cell;
        if bytes.len() != expected {
            return Err(Error::format(
                &frames_path,
                format!("{} bytes, header promises {expected}", bytes.len()),
            ));
        }
        let mut data = Vec::with_capacity(header.frame_count * cells * encodings.len());
        let mut rest = bytes.as_slice();
        for _ in 0..header.frame_count {
            for e in &encodings {
                let (block, after) = rest.split_at(cells * e.bytes());
                e.unpack(block, &mut data);
                rest = after;
            }
        }
        let stats = header.read_stats(dir)?;
        Ok(Self {
            header,
            data,
            stats,
        })
    }

    /// Statistics field `name`, or `None` if the run did not record it.
    pub fn stat(&self, name: &str) -> Option<&[f32]> {
        let st = self.header.stats.as_ref()?;
        let f = st.fields.iter().position(|n| n == name)?;
        let n = self.header.nx * self.header.ny;
        Some(&self.stats.as_ref()?[f * n..(f + 1) * n])
    }

    /// Field `name` of frame `k`, or `None` if the run does not have that field.
    pub fn field(&self, name: &str, k: usize) -> Option<&[f32]> {
        let f = self.header.fields.iter().position(|n| n == name)?;
        let n = self.header.nx * self.header.ny;
        let start = (k * self.header.fields.len() + f) * n;
        Some(&self.data[start..start + n])
    }

    /// Frame `k` of the free-surface elevation.
    pub fn frame(&self, k: usize) -> &[f32] {
        self.field("eta", k).expect("every run has an eta field")
    }
}
