use crate::hull::Point;
use std::fs;
use std::io;
use std::path::Path;

pub fn load_geolife_plt(path: &Path) -> io::Result<Vec<Point>> {
    let content = fs::read_to_string(path)?;
    Ok(parse_plt_content(&content))
}

pub fn parse_plt_content(content: &str) -> Vec<Point> {
    let lines: Vec<&str> = content.lines().collect();
    if lines.len() <= 6 { return vec![]; }
    let raw: Vec<(f64, f64)> = lines[6..].iter()
        .filter_map(|line| {
            let parts: Vec<&str> = line.split(',').collect();
            if parts.len() < 2 { return None; }
            let lat = parts[0].trim().parse::<f64>().ok()?;
            let lon = parts[1].trim().parse::<f64>().ok()?;
            Some((lat, lon))
        })
        .collect();
    if raw.is_empty() { return vec![]; }
    let lat_ref = raw[0].0.to_radians();
    raw.iter().map(|(lat, lon)| Point {
        x: lon * lat_ref.cos() * 111_320.0,
        y: lat * 110_540.0,
    }).collect()
}

pub fn parse_plt_with_ref(content: &str, lat_ref: f64) -> Vec<Point> {
    let lines: Vec<&str> = content.lines().collect();
    if lines.len() <= 6 { return vec![]; }
    lines[6..].iter()
        .filter_map(|line| {
            let parts: Vec<&str> = line.split(',').collect();
            if parts.len() < 2 { return None; }
            let lat = parts[0].trim().parse::<f64>().ok()?;
            let lon = parts[1].trim().parse::<f64>().ok()?;
            Some(Point { x: lon * lat_ref.cos() * 111_320.0, y: lat * 110_540.0 })
        })
        .collect()
}

fn collect_plt_files(dir: &Path) -> io::Result<Vec<std::path::PathBuf>> {
    let mut result = Vec::new();
    for entry in fs::read_dir(dir)? {
        let path = entry?.path();
        if path.is_dir() {
            result.extend(collect_plt_files(&path)?);
        } else if path.extension().map_or(false, |e| e == "plt") {
            result.push(path);
        }
    }
    Ok(result)
}

pub fn load_geolife_dir(dir: &Path) -> io::Result<Vec<Point>> {
    let mut paths = collect_plt_files(dir)?;
    paths.sort();
    let mut lat_ref: Option<f64> = None;
    for p in &paths {
        let content = fs::read_to_string(p)?;
        let lines: Vec<&str> = content.lines().collect();
        if lines.len() > 6 {
            if let Some(first) = lines[6].split(',').next()
                .and_then(|s| s.trim().parse::<f64>().ok())
            {
                lat_ref = Some(first.to_radians());
                break;
            }
        }
    }
    let lat_ref = lat_ref.unwrap_or(0.0);
    let mut all = Vec::new();
    for p in &paths {
        let content = fs::read_to_string(p)?;
        all.extend(parse_plt_with_ref(&content, lat_ref));
    }
    Ok(all)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_minimal_plt() {
        let content = "Geolife trajectory\nWGS 84\nAltitude is in Feet\n\
Reserved 3\nReserved 4\nReserved 5\n\
39.906374,116.391517,0,492,39744.1486111111,2008-10-23,03:33:59\n\
39.906327,116.391487,0,492,39744.1489583333,2008-10-23,03:33:59\n";
        let pts = parse_plt_content(content);
        assert_eq!(pts.len(), 2);
        let lat_ref = 39.906374_f64.to_radians();
        let x0 = 116.391517 * lat_ref.cos() * 111_320.0;
        let y0 = 39.906374 * 110_540.0;
        assert!((pts[0].x - x0).abs() < 1.0, "x mismatch");
        assert!((pts[0].y - y0).abs() < 1.0, "y mismatch");
    }
}
