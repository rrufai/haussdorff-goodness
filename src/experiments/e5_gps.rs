use std::fs;
use std::io::Write;
use std::path::Path;

use crate::hull::{Measure, StreamingHull};
use crate::metrics::{convex_hull, hausdorff_dist, area_error};
use crate::gps::load_geolife_dir;

const K_VALUES: &[usize] = &[5, 10, 20, 50, 100, 200];
const MAX_PTS: usize = 50_000;

pub fn run(output_dir: &Path, data_dir: &Path) {
    let geolife_dir = data_dir.join("geolife");
    if !geolife_dir.exists() {
        eprintln!("E5: data/geolife/ not found -- skipping.");
        eprintln!("  Download GeoLife from: https://www.microsoft.com/en-us/research/project/geolife-building-social-networks-using-human-location-history/");
        eprintln!("  Extract to data/geolife/ and re-run.");
        return;
    }
    let all_pts = match load_geolife_dir(&geolife_dir) {
        Ok(v) => v,
        Err(e) => { eprintln!("E5: failed to load GPS data: {e}"); return; }
    };
    let pts: Vec<_> = all_pts.into_iter().take(MAX_PTS).collect();
    eprintln!("E5: loaded {} GPS points", pts.len());
    let exact = convex_hull(&pts);

    fs::create_dir_all(output_dir).unwrap();
    let path = output_dir.join("e5_gps.csv");
    let mut f = fs::File::create(&path).unwrap();
    writeln!(f, "k,hausdorff_err,area_err").unwrap();

    for &k in K_VALUES {
        let mut sh = StreamingHull::new(k, Measure::Height);
        for &p in &pts { sh.insert(p); }
        let approx = sh.hull_vertices();
        let hd = hausdorff_dist(&approx, &exact);
        let ae = area_error(&approx, &exact);
        writeln!(f, "{k},{hd:.6e},{ae:.6e}").unwrap();
        eprintln!("E5: k={k} -> hd={hd:.4e}");
    }
    println!("E5 -> {}", path.display());
}
