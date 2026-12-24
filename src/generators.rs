use crate::hull::Point;
use rand::{Rng, SeedableRng};
use rand::rngs::StdRng;
use std::f64::consts::PI;

pub fn random_disk(n: usize, seed: u64) -> Vec<Point> {
    let mut rng = StdRng::seed_from_u64(seed);
    (0..n).map(|_| {
        let r = rng.gen::<f64>().sqrt();
        let theta = rng.gen::<f64>() * 2.0 * PI;
        Point { x: r * theta.cos(), y: r * theta.sin() }
    }).collect()
}

/// n points on the boundary of an axis-aligned ellipse (semi-axes aspect and 1) using
/// equal-angle parametrisation: x=aspect*cos(theta), y=sin(theta). Note: equal-angle
/// is not uniform arclength (boundary speed varies as sqrt(aspect^2*sin^2+cos^2)).
/// Points are shuffled into a random streaming order. aspect=2.0 gives a 2:1 ellipse.
pub fn ellipse_stream(n: usize, aspect: f64, seed: u64) -> Vec<Point> {
    use std::f64::consts::TAU;
    // Equal-angle parametrisation: not uniform arclength, but every point is on the boundary.
    let mut pts: Vec<Point> = (0..n).map(|i| {
        let theta = TAU * i as f64 / n as f64;
        Point { x: aspect * theta.cos(), y: theta.sin() }
    }).collect();
    let mut rng = StdRng::seed_from_u64(seed);
    for i in (1..n).rev() {
        let j = rng.gen_range(0..=i);
        pts.swap(i, j);
    }
    pts
}

pub fn jagged_convex_poly(n: usize, seed: u64) -> Vec<Point> {
    let mut rng = StdRng::seed_from_u64(seed);
    (0..n).map(|i| {
        let theta = 2.0 * PI * i as f64 / n as f64;
        let jitter: f64 = rng.gen::<f64>() * 0.05;
        let r = if i % 2 == 0 { 1.0 + jitter } else { 0.6 + jitter };
        Point { x: r * theta.cos(), y: r * theta.sin() }
    }).collect()
}

pub fn random_convex_poly(n: usize, seed: u64) -> Vec<Point> {
    use std::f64::consts::TAU;
    let mut rng = StdRng::seed_from_u64(seed);
    let mut angles: Vec<f64> = (0..n).map(|_| rng.gen::<f64>() * TAU).collect();
    angles.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let verts: Vec<Point> = angles.windows(2)
        .map(|w| { let d = w[1]-w[0]; Point { x: d.cos(), y: d.sin() } })
        .scan(Point{x:0.0,y:0.0}, |acc, v| {
            acc.x += v.x; acc.y += v.y; Some(*acc)
        })
        .collect();
    let cx = verts.iter().map(|p| p.x).sum::<f64>() / verts.len() as f64;
    let cy = verts.iter().map(|p| p.y).sum::<f64>() / verts.len() as f64;
    verts.iter().map(|p| Point { x: p.x-cx, y: p.y-cy }).collect()
}

/// n points uniformly on the unit circle boundary, in a random streaming order.
/// Every point is an exact hull vertex, so the exact hull is an n-gon.
/// This is the right generator for validating O(1/k^2) streaming hull bounds.
pub fn circle_boundary_stream(n: usize, seed: u64) -> Vec<Point> {
    use std::f64::consts::TAU;
    // Place n evenly-spaced points on the unit circle, then permute randomly
    let mut pts: Vec<Point> = (0..n).map(|i| {
        let theta = TAU * i as f64 / n as f64;
        Point { x: theta.cos(), y: theta.sin() }
    }).collect();
    // Fisher-Yates shuffle
    let mut rng = StdRng::seed_from_u64(seed);
    for i in (1..n).rev() {
        let j = rng.gen_range(0..=i);
        pts.swap(i, j);
    }
    pts
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::metrics::convex_hull;

    #[test]
    fn disk_has_n_points() {
        let pts = random_disk(500, 42);
        assert_eq!(pts.len(), 500);
    }

    #[test]
    fn disk_points_inside_unit_circle() {
        let pts = random_disk(1000, 7);
        for p in &pts {
            assert!(p.x.powi(2) + p.y.powi(2) <= 1.0 + 1e-10);
        }
    }

    #[test]
    fn ellipse_aspect_ratio() {
        // All points are on the boundary: x = 2*cos(theta), y = sin(theta).
        // With enough points we approach the theoretical semi-axes exactly.
        let pts = ellipse_stream(2000, 2.0, 1);
        let max_x = pts.iter().map(|p| p.x.abs()).fold(0.0_f64, f64::max);
        let max_y = pts.iter().map(|p| p.y.abs()).fold(0.0_f64, f64::max);
        let ratio = max_x / max_y;
        assert!(ratio > 1.8 && ratio < 2.2, "aspect ratio {:.4} not ~2", ratio);
        // All points must be on the ellipse boundary (tolerance for float rounding).
        for p in &pts {
            let r = (p.x / 2.0).powi(2) + p.y.powi(2);
            assert!((r - 1.0).abs() < 1e-9, "point ({:.4},{:.4}) not on ellipse: r²={:.8}", p.x, p.y, r);
        }
    }

    #[test]
    fn jagged_hull_has_many_vertices() {
        let pts = jagged_convex_poly(100, 0);
        let hull = convex_hull(&pts);
        assert!(hull.len() >= 25, "expected hull with 40+ vertices, got {}", hull.len());
    }
}
