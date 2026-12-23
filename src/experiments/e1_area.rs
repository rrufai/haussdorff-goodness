use std::fs;
use std::io::Write;
use std::path::Path;

use crate::hull::{Measure, StreamingHull};
use crate::metrics::{convex_hull, hausdorff_dist, area_error};
use crate::generators::circle_boundary_stream;
use crate::metrics::diam;

const K_VALUES: &[usize] = &[3, 4, 5, 6, 8, 10, 15, 20, 30, 50, 75, 100, 150, 200];
const N: usize = 10_000;
const N_SEEDS: u64 = 10;

pub fn run(output_dir: &Path) {
    fs::create_dir_all(output_dir).unwrap();
    let path = output_dir.join("e1e2_errors.csv");
    let mut f = fs::File::create(&path).unwrap();
    writeln!(f, "k,measure,mean_area_err,std_area_err,mean_hd_err,std_hd_err").unwrap();

    for &k in K_VALUES {
        for &m in &[Measure::Area, Measure::Height, Measure::Angle, Measure::Beta, Measure::Perimeter, Measure::Base] {
            let label = match m {
                Measure::Area      => "area",
                Measure::Height    => "height",
                Measure::Angle     => "angle",
                Measure::Beta      => "beta",
                Measure::Perimeter => "perimeter",
                Measure::Base      => "base",
            };
            let mut area_errs = Vec::new();
            let mut hd_errs   = Vec::new();

            for seed in 0..N_SEEDS {
                let pts   = circle_boundary_stream(N, seed * 1000 + k as u64);
                let exact = convex_hull(&pts);
                let d = diam(&exact);
                let mut sh = StreamingHull::new(k, m);
                for &p in &pts { sh.insert(p); }
                let approx = sh.hull_vertices();
                area_errs.push(area_error(&approx, &exact));
                let hd = if d > 1e-14 { hausdorff_dist(&approx, &exact) / d } else { 0.0 };
                hd_errs.push(hd);
            }

            let mean_a = crate::stats::mean(&area_errs);
            let std_a  = crate::stats::std_dev(&area_errs, mean_a);
            let mean_h = crate::stats::mean(&hd_errs);
            let std_h  = crate::stats::std_dev(&hd_errs, mean_h);

            writeln!(f, "{k},{label},{mean_a:.8e},{std_a:.8e},{mean_h:.8e},{std_h:.8e}").unwrap();
        }
        eprintln!("E1/E2: k={k} done");
    }
    println!("E1/E2 -> {}", path.display());
}
