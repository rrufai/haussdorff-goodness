use std::path::PathBuf;
use streaming_hull_experiments::experiments::{e1_area, e2_hausdorff, e3_constants, e4_timing, e5_gps, e6_airports, e7_earthquakes};

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let experiment = args.iter().position(|a| a == "--experiment")
        .and_then(|i| args.get(i+1))
        .map(|s| s.as_str())
        .unwrap_or("all");
    let output_dir: PathBuf = args.iter().position(|a| a == "--output")
        .and_then(|i| args.get(i+1))
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from("results"));
    let data_dir: PathBuf = args.iter().position(|a| a == "--data-dir")
        .and_then(|i| args.get(i+1))
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from("data"));

    match experiment {
        "e1" => e1_area::run(&output_dir),
        "e2" => e2_hausdorff::run(&output_dir),
        "e3" => e3_constants::run(&output_dir),
        "e4" => e4_timing::run(&output_dir),
        "e5" => e5_gps::run(&output_dir, &data_dir),
        "e6" => e6_airports::run(&output_dir, &data_dir),
        "e7" => e7_earthquakes::run(&output_dir, &data_dir),
        "all" => {
            e1_area::run(&output_dir);
            e2_hausdorff::run(&output_dir);
            e3_constants::run(&output_dir);
            e4_timing::run(&output_dir);
            e5_gps::run(&output_dir, &data_dir);
            e6_airports::run(&output_dir, &data_dir);
            e7_earthquakes::run(&output_dir, &data_dir);
        }
        other => eprintln!("Unknown experiment: {other}. Use e1|e2|e3|e4|e5|e6|e7|all"),
    }
}
