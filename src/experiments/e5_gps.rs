use std::fs;
use std::io::Write;
use std::path::Path;

use crate::hull::{Measure, StreamingHull};
use crate::metrics::{convex_hull, hausdorff_dist, area_error};
use crate::gps::load_geolife_dir;

const K_VALUES: &[usize] = &[5, 10, 20, 50, 100, 200];
const MAX_PTS: usize = 50_000;

const GPS_DATA_SUBDIR: &str = "gps/geolife_user000";
const MANIFEST_HASH: &str =
    "f81ac76363b96e9a819763c45beec6a713f201fc943d0f7d85a0b832a4a75f90";

pub fn run(output_dir: &Path, data_dir: &Path) {
    let gps_dir = data_dir.join(GPS_DATA_SUBDIR);
    if !gps_dir.exists() {
        eprintln!("E5: data/{} not found -- skipping.", GPS_DATA_SUBDIR);
        eprintln!("  Manifest SHA-256: {}", MANIFEST_HASH);
        eprintln!("  The input files should be committed to the repository under data/{}.", GPS_DATA_SUBDIR);
        return;
    }
    let all_pts = match load_geolife_dir(&gps_dir) {
        Ok(v) => v,
        Err(e) => { eprintln!("E5: failed to load GPS data: {e}"); return; }
    };
    let pts: Vec<_> = all_pts.into_iter().take(MAX_PTS).collect();
    eprintln!("E5: loaded {} GPS points (source: GeoLife 1.3 user 000, manifest {}...)",
        pts.len(), &MANIFEST_HASH[..16]);
    let exact = convex_hull(&pts);

    fs::create_dir_all(output_dir).unwrap();
    let path = output_dir.join("e5_gps.csv");
    let mut f = fs::File::create(&path).unwrap();
    writeln!(f, "k,hausdorff_err,area_err").unwrap();

    for &k in K_VALUES {
        let mut sh = StreamingHull::new(k, Measure::Area);
        for &p in &pts { sh.insert(p); }
        let approx = sh.hull_vertices();
        let hd = hausdorff_dist(&approx, &exact);
        let ae = area_error(&approx, &exact);
        writeln!(f, "{k},{hd:.6e},{ae:.6e}").unwrap();
        eprintln!("E5: k={k} -> hd={hd:.4e}");
    }
    println!("E5 -> {}", path.display());
}
