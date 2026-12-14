//! The picture in docs/pool/plan.md, step 2: a pool's end wall of twenty modules, fired together
//! and fired in turn.
//!
//!     cargo run --profile test -p wavesim --example module_row -- out/module-row
//!     uv run -q --python 3.12 --with numpy --with matplotlib python tools/module_row.py \
//!         out/module-row img/pool/module-row.png
//!
//! A pool 100 m wide and 120 m long, 4 m deep, with a 0.8 m solitary wave asked of every module.
//! Writes one `f32` grid of the surface per picture and `row.json` to say what they are. A few
//! minutes on one efficiency core.

use std::fs;
use std::path::PathBuf;

use wavecore::{Bathymetry, Dispersion, FluxHistory, FluxSource, G, Grid, Order, Solver, State};

const DEPTH: f64 = 4.0;
const HEIGHT: f64 = 0.8;
const WIDTH: f64 = 100.0;
const MODULES: usize = 20;

fn main() {
    let out = PathBuf::from(std::env::args().nth(1).expect("where to write"));
    fs::create_dir_all(&out).expect("a directory to write to");

    let speed = (G * (DEPTH + HEIGHT)).sqrt();
    let rate = (3.0 * HEIGHT / (4.0 * DEPTH * DEPTH * (DEPTH + HEIGHT))).sqrt() * speed;
    // The push lasts about 7.6 / rate seconds; its middle is this long after the start.
    let middle = 7.6 / rate;
    let grid = Grid::new(240, 200, 0.5, 0.5);

    let mut pictures = Vec::new();
    for (angle, times) in [(0.0f64, vec![9.0]), (30.0, vec![4.0, 9.0, 14.0])] {
        let (sin, cos) = angle.to_radians().sin_cos();
        let push = FluxHistory::from_fn(0.02, 2.0 * middle, |t| {
            speed * HEIGHT * cos / (rate * (t - middle)).cosh().powi(2)
        });
        let delay = WIDTH / MODULES as f64 * sin / speed;
        let solver = Solver::new(grid, Bathymetry::flat(&grid, DEPTH))
            .with_order(Order::Fifth)
            .with_dispersion(Dispersion::default())
            .with_flux_sources(FluxSource::at_wall(0.0, push).row(0.0, WIDTH, MODULES, delay));
        let mut s = State::lake_at_rest(&grid, &solver.bed, 0.0);
        for after in times {
            while s.time < middle + after {
                let dt = solver.stable_dt(&s).min(middle + after - s.time + 1e-9);
                solver.step(&mut s, dt);
            }
            let name = format!("a{angle:.0}-t{after:.0}.f32");
            let eta: Vec<u8> = grid
                .interior()
                .map(|(i, j)| s.h[grid.idx(i, j)] + solver.bed.b[grid.idx(i, j)])
                .flat_map(|e| (e as f32).to_le_bytes())
                .collect();
            fs::write(out.join(&name), eta).expect("a picture written");
            pictures.push(serde_json::json!({
                "file": name, "angle_deg": angle, "delay_s": delay, "after_s": after,
            }));
        }
    }
    let about = serde_json::json!({
        "nx": grid.nx, "ny": grid.ny, "dx": grid.dx, "dy": grid.dy, "depth_m": DEPTH,
        "height_m": HEIGHT, "speed_m_s": speed, "modules": MODULES, "pictures": pictures,
    });
    fs::write(out.join("row.json"), format!("{about:#}\n")).expect("row.json written");
}
