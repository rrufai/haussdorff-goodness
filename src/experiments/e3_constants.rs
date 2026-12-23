use std::fs;
use std::io::Write;
use std::path::Path;

use crate::hull::{Measure, StreamingHull, Point};
use crate::metrics::{convex_hull, area_error};
use crate::generators::{random_disk, ellipse_stream, jagged_convex_poly};

const K: usize = 50;
const N: usize = 10_000;
const N_SEEDS: u64 = 50;

type Stream = fn(usize, u64) -> Vec<Point>;

pub fn run(output_dir: &Path) {
    fs::create_dir_all(output_dir).unwrap();
    let path = output_dir.join("e3_constants.csv");
    let mut f = fs::File::create(&path).unwrap();
    writeln!(f, "stream,measure,mean_constant,std_constant").unwrap();

    let streams: &[(&str, Stream)] = &[
        ("disk",    |n, s| random_disk(n, s)),
        ("ellipse", |n, s| ellipse_stream(n, 10.0, s)),
        ("jagged",  |n, s| jagged_convex_poly(n, s)),
    ];

    for &(stream_name, gen) in streams {
        for &m in &[Measure::Area, Measure::Height, Measure::Angle, Measure::Beta, Measure::Perimeter, Measure::Base] {
            let label = match m {
                Measure::Area      => "area",
                Measure::Height    => "height",
                Measure::Angle     => "angle",
                Measure::Beta      => "beta",
                Measure::Perimeter => "perimeter",
                Measure::Base      => "base",
            };
            let mut constants = Vec::new();
            for seed in 0..N_SEEDS {
                let pts   = gen(N, seed);
                let exact = convex_hull(&pts);
                let mut sh = StreamingHull::new(K, m);
                for &p in &pts { sh.insert(p); }
                let approx = sh.hull_vertices();
                let err = area_error(&approx, &exact);
                constants.push(err * (K * K) as f64);
            }
            let mu  = crate::stats::mean(&constants);
            let std = crate::stats::std_dev(&constants, mu);
            writeln!(f, "{stream_name},{label},{mu:.6e},{std:.6e}").unwrap();
        }
        eprintln!("E3: {stream_name} done");
    }
    println!("E3 -> {}", path.display());
}
