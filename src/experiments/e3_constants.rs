use std::fs;
use std::io::Write;
use std::path::Path;

use crate::hull::{ALL_MEASURES, measure_label, StreamingHull, Point};
use crate::metrics::{convex_hull, area_error};
use crate::generators::{random_disk, ellipse_stream, jagged_convex_poly};

// k values used for fitting error(k) = C/k². Must have k >= 3.
const K_FIT: &[usize] = &[10, 15, 20, 30, 50, 75, 100];
const N: usize = 2_000;
const N_SEEDS: u64 = 20;

type Stream = fn(usize, u64) -> Vec<Point>;

pub fn run(output_dir: &Path) {
    fs::create_dir_all(output_dir).unwrap();
    let path = output_dir.join("e3_constants.csv");
    let mut f = fs::File::create(&path).unwrap();
    writeln!(f, "stream,measure,mean_constant,std_constant").unwrap();

    let streams: &[(&str, Stream)] = &[
        ("disk",    |n, s| random_disk(n, s)),
        ("ellipse", |n, s| ellipse_stream(n, 2.0, s)),
        ("jagged",  |n, s| jagged_convex_poly(n, s)),
    ];

    for &(stream_name, gen) in streams {
        for &m in ALL_MEASURES {
            let label = measure_label(m);
            let mut constants = Vec::new();
            for seed in 0..N_SEEDS {
                let pts   = gen(N, seed);
                let exact = convex_hull(&pts);
                // Fit C via OLS on the model err(k) = C/k²:
                //   minimise Σ (err_k - C/k²)² → C = Σ(err_k / k²) / Σ(1/k⁴)
                let mut num = 0.0_f64;
                let mut den = 0.0_f64;
                for &k in K_FIT {
                    let mut sh = StreamingHull::new(k, m);
                    for &p in &pts { sh.insert(p); }
                    let approx = sh.hull_vertices();
                    let err = area_error(&approx, &exact);
                    let k2 = (k * k) as f64;
                    num += err / k2;
                    den += 1.0 / (k2 * k2);
                }
                let c = if den > 0.0 { num / den } else { 0.0 };
                constants.push(c);
            }
            let mu  = crate::stats::mean(&constants);
            let std = crate::stats::std_dev(&constants, mu);
            writeln!(f, "{stream_name},{label},{mu:.6e},{std:.6e}").unwrap();
        }
        eprintln!("E3: {stream_name} done");
    }
    println!("E3 -> {}", path.display());
}
