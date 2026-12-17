use std::fs;
use std::io::Write;
use std::path::Path;
use std::time::Instant;

use crate::hull::{Measure, StreamingHull};
use crate::generators::random_disk;

const K: usize = 50;
const N_VALUES: &[usize] = &[1_000, 2_000, 5_000, 10_000, 20_000, 50_000, 100_000];
const N_RUNS: usize = 5;

pub fn run(output_dir: &Path) {
    fs::create_dir_all(output_dir).unwrap();
    let path = output_dir.join("e4_timing.csv");
    let mut f = fs::File::create(&path).unwrap();
    writeln!(f, "n,mean_ns_per_insert,std_ns_per_insert").unwrap();

    for &n in N_VALUES {
        let mut timings = Vec::new();
        for run in 0..N_RUNS {
            let pts = random_disk(n, run as u64 * 1000 + n as u64);
            let mut sh = StreamingHull::new(K, Measure::Area);
            let start = Instant::now();
            for &p in &pts { sh.insert(p); }
            let elapsed_ns = start.elapsed().as_nanos() as f64;
            timings.push(elapsed_ns / n as f64);
        }
        let mu  = timings.iter().sum::<f64>() / timings.len() as f64;
        let std = (timings.iter().map(|x| (x-mu).powi(2)).sum::<f64>() / timings.len() as f64).sqrt();
        writeln!(f, "{n},{mu:.2},{std:.2}").unwrap();
        eprintln!("E4: n={n} -> {mu:.1} ns/insert");
    }
    println!("E4 -> {}", path.display());
}
