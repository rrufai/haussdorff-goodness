use std::fs;
use std::io::Write;
use std::path::Path;

use crate::hull::{Measure, StreamingHull};
use crate::metrics::{convex_hull, hausdorff_dist, area_error};

const K_VALUES: &[usize] = &[5, 10, 20, 50, 100, 200];
// OpenFlights airports.dat (no auth required):
// https://raw.githubusercontent.com/jpatokal/openflights/master/data/airports.dat
// Fields: id,name,city,country,iata,icao,lat,lon,...
const AIRPORTS_URL: &str =
    "https://raw.githubusercontent.com/jpatokal/openflights/master/data/airports.dat";

/// Minimal RFC-4180 CSV field splitter that handles quoted fields containing commas.
fn csv_split(line: &str) -> Vec<String> {
    let mut fields = Vec::new();
    let mut field = String::new();
    let mut in_quotes = false;
    let mut chars = line.chars().peekable();
    while let Some(c) = chars.next() {
        match c {
            '"' => {
                if in_quotes && chars.peek() == Some(&'"') {
                    chars.next();
                    field.push('"');
                } else {
                    in_quotes = !in_quotes;
                }
            }
            ',' if !in_quotes => {
                fields.push(field.clone());
                field.clear();
            }
            other => field.push(other),
        }
    }
    fields.push(field);
    fields
}

fn load_airports(cache_path: &Path) -> Vec<crate::hull::Point> {
    let raw = if cache_path.exists() {
        fs::read_to_string(cache_path).unwrap()
    } else {
        eprintln!("E6: downloading airports data...");
        let response = match ureq::get(AIRPORTS_URL).call() {
            Ok(r) => r,
            Err(e) => { eprintln!("E6: download failed: {e}"); return vec![]; }
        };
        let text = response.into_string().unwrap();
        fs::create_dir_all(cache_path.parent().unwrap()).unwrap();
        fs::write(cache_path, &text).unwrap();
        text
    };

    // Parse with a minimal RFC-4180-aware CSV reader to handle quoted fields
    // containing commas (e.g. "Harstad/Narvik Airport, Evenes").
    // Fields: id,name,city,country,iata,icao,lat,lon,...  (lat=col6, lon=col7, 0-indexed)
    let mut pts = Vec::new();
    let mut rejected = 0usize;
    for line in raw.lines() {
        let fields = csv_split(line);
        if fields.len() < 8 { rejected += 1; continue; }
        let lat_s = fields[6].trim().trim_matches('"');
        let lon_s = fields[7].trim().trim_matches('"');
        if let (Ok(lat), Ok(lon)) = (lat_s.parse::<f64>(), lon_s.parse::<f64>()) {
            pts.push(crate::hull::Point::new(lon, lat));
        } else {
            rejected += 1;
        }
    }
    if rejected > 0 {
        eprintln!("E6: airports: {} lines rejected (unparseable lat/lon)", rejected);
    }
    pts
}

pub fn run(output_dir: &Path, data_dir: &Path) {
    let cache = data_dir.join("airports.dat");
    let pts = load_airports(&cache);
    if pts.is_empty() { eprintln!("E6: no airport data -- skipping"); return; }
    eprintln!("E6: loaded {} airports", pts.len());

    let exact = convex_hull(&pts);
    eprintln!("E6: exact hull has {} vertices", exact.len());

    fs::create_dir_all(output_dir).unwrap();
    let path = output_dir.join("e6_airports.csv");
    let mut f = fs::File::create(&path).unwrap();
    writeln!(f, "k,hausdorff_err,area_err").unwrap();

    for &k in K_VALUES {
        let mut sh = StreamingHull::new(k, Measure::Area);
        for &p in &pts { sh.insert(p); }
        let approx = sh.hull_vertices();
        let hd = hausdorff_dist(&approx, &exact);
        let ae = area_error(&approx, &exact);
        writeln!(f, "{k},{hd:.6e},{ae:.6e}").unwrap();
        eprintln!("E6: k={k} -> hd={hd:.4e}");
    }
    println!("E6 -> {}", path.display());
}
