use haecceity::read_step_file;
use std::{env, hint::black_box, path::PathBuf, time::Instant};

fn main() {
    let path = PathBuf::from(env::args_os().nth(1).expect("Pass the STEP path"));
    let part = read_step_file(&path).expect("STEP import failed");
    for call in 1..=2 {
        let start = Instant::now();
        let meshes = black_box(part.mesh(0.04612169043943646, 0.3));
        let elapsed = start.elapsed().as_secs_f64();
        let mut triangles = 0;
        let mut unconverged = 0;
        let mut refused = 0;
        for mesh in &meshes {
            match mesh {
                Ok(face) => {
                    triangles += face.triangles.len();
                    unconverged += usize::from(!face.converged);
                }
                Err(_) => refused += 1,
            }
        }
        println!(
            "call={call} seconds={elapsed:.6} faces={} triangles={triangles} unconverged={unconverged} refused={refused}",
            meshes.len()
        );
    }
}
