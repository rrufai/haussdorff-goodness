use std::fs;
use std::io::Write;
use std::path::Path;

use crate::hull::{Measure, StreamingHull};
use crate::metrics::{convex_hull, hausdorff_dist, area_error};

const K_VALUES: &[usize] = &[5, 10, 20, 50, 100, 200];
// USGS M4.5+ earthquakes, past 30 days (no auth required):
// https://earthquake.usgs.gov/earthquakes/feed/v1.0/summary/4.5_month.csv
// CSV header: time,latitude,longitude,depth,mag,...
const QUAKE_URL: &str =
    "https://earthquake.usgs.gov/earthquakes/feed/v1.0/summary/4.5_month.csv";

fn load_earthquakes(cache_path: &Path) -> Vec<crate::hull::Point> {
    let raw = if cache_path.exists() {
        fs::read_to_string(cache_path).unwrap()
    } else {
        eprintln!("E7: downloading earthquake data...");
        let response = match ureq::get(QUAKE_URL).call() {
            Ok(r) => r,
            Err(e) => { eprintln!("E7: download failed: {e}"); return vec![]; }
        };
        let text = response.into_string().unwrap();
        fs::create_dir_all(cache_path.parent().unwrap()).unwrap();
        fs::write(cache_path, &text).unwrap();
        text
    };

    let mut pts = Vec::new();
    let mut header = true;
    for line in raw.lines() {
        if header { header = false; continue; }
        let fields: Vec<&str> = line.splitn(5, ',').collect();
        if fields.len() < 3 { continue; }
        if let (Ok(lat), Ok(lon)) = (fields[1].parse::<f64>(), fields[2].parse::<f64>()) {
            pts.push(crate::hull::Point::new(lon, lat));
        }
    }
    pts
}

pub fn run(output_dir: &Path, data_dir: &Path) {
    let cache = data_dir.join("earthquakes_4.5_month.csv");
    let pts = load_earthquakes(&cache);
    if pts.is_empty() { eprintln!("E7: no earthquake data -- skipping"); return; }
    eprintln!("E7: loaded {} earthquakes", pts.len());

    let exact = convex_hull(&pts);
    eprintln!("E7: exact hull has {} vertices", exact.len());

    fs::create_dir_all(output_dir).unwrap();
    let path = output_dir.join("e7_earthquakes.csv");
    let mut f = fs::File::create(&path).unwrap();
    writeln!(f, "k,hausdorff_err,area_err").unwrap();

    for &k in K_VALUES {
        let mut sh = StreamingHull::new(k, Measure::Area);
        for &p in &pts { sh.insert(p); }
        let approx = sh.hull_vertices();
        let hd = hausdorff_dist(&approx, &exact);
        let ae = area_error(&approx, &exact);
        writeln!(f, "{k},{hd:.6e},{ae:.6e}").unwrap();
        eprintln!("E7: k={k} -> hd={hd:.4e}");
    }
    println!("E7 -> {}", path.display());
}
