use crate::hull::Point;

pub fn convex_hull(pts: &[Point]) -> Vec<Point> {
    let mut s: Vec<Point> = pts.to_vec();
    s.sort_by(|a, b| a.x.partial_cmp(&b.x).unwrap().then(a.y.partial_cmp(&b.y).unwrap()));
    let n = s.len();
    if n < 3 { return s; }
    let mut hull: Vec<Point> = Vec::with_capacity(2 * n);
    for &p in &s {
        while hull.len() >= 2 && cross2(hull[hull.len()-2], hull[hull.len()-1], p) <= 0.0 {
            hull.pop();
        }
        hull.push(p);
    }
    let lower_len = hull.len();
    for &p in s.iter().rev() {
        while hull.len() > lower_len && cross2(hull[hull.len()-2], hull[hull.len()-1], p) <= 0.0 {
            hull.pop();
        }
        hull.push(p);
    }
    hull.pop();
    hull
}

fn cross2(o: Point, a: Point, b: Point) -> f64 {
    (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x)
}

pub fn polygon_area(hull: &[Point]) -> f64 {
    let n = hull.len();
    if n < 3 { return 0.0; }
    // Center at hull[0] to avoid catastrophic cancellation at large coordinates.
    let ox = hull[0].x; let oy = hull[0].y;
    let mut s = 0.0;
    for i in 1..n-1 {
        let ax = hull[i].x - ox; let ay = hull[i].y - oy;
        let bx = hull[i+1].x - ox; let by = hull[i+1].y - oy;
        s += ax * by - bx * ay;
    }
    s.abs() / 2.0
}

fn pt_to_seg(p: Point, a: Point, b: Point) -> f64 {
    let dx = b.x - a.x; let dy = b.y - a.y;
    let len2 = dx*dx + dy*dy;
    if len2 < 1e-28 { return ((p.x-a.x).powi(2)+(p.y-a.y).powi(2)).sqrt(); }
    let t = ((p.x-a.x)*dx + (p.y-a.y)*dy) / len2;
    let t = t.clamp(0.0, 1.0);
    let cx = a.x + t*dx; let cy = a.y + t*dy;
    ((p.x-cx).powi(2)+(p.y-cy).powi(2)).sqrt()
}

fn directed_hausdorff(a: &[Point], b: &[Point]) -> f64 {
    let m = b.len();
    a.iter().map(|&p| {
        (0..m).map(|i| pt_to_seg(p, b[i], b[(i+1)%m]))
            .fold(f64::INFINITY, f64::min)
    }).fold(0.0_f64, f64::max)
}

pub fn diam(pts: &[Point]) -> f64 {
    let n = pts.len();
    let mut best = 0.0_f64;
    for i in 0..n {
        for j in i+1..n {
            let d = ((pts[i].x-pts[j].x).powi(2)+(pts[i].y-pts[j].y).powi(2)).sqrt();
            if d > best { best = d; }
        }
    }
    best
}

pub fn hausdorff_dist(a: &[Point], b: &[Point]) -> f64 {
    directed_hausdorff(a, b).max(directed_hausdorff(b, a))
}

pub fn area_error(approx: &[Point], exact: &[Point]) -> f64 {
    let ae = polygon_area(exact);
    // Return 0.0 only for genuinely zero-area inputs (degenerate exact hull).
    // Do not threshold on absolute area: a small positive area can still have
    // relative error 1 when the approximation loses all area.
    if ae == 0.0 { return 0.0; }
    ((ae - polygon_area(approx)) / ae).max(0.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pt(x: f64, y: f64) -> Point { Point { x, y } }

    #[test]
    fn unit_square_area() {
        let sq = vec![pt(0.,0.), pt(1.,0.), pt(1.,1.), pt(0.,1.)];
        assert!((polygon_area(&sq) - 1.0).abs() < 1e-10);
    }

    #[test]
    fn convex_hull_triangle() {
        let pts = vec![pt(0.,0.), pt(1.,0.), pt(0.5,1.), pt(0.5,0.3)];
        let hull = convex_hull(&pts);
        assert_eq!(hull.len(), 3);
    }

    #[test]
    fn hausdorff_self_zero() {
        let pts = vec![pt(0.,0.), pt(1.,0.), pt(0.5,1.)];
        assert!(hausdorff_dist(&pts, &pts) < 1e-10);
    }

    #[test]
    fn polygon_area_translated() {
        // Shoelace must not cancel at large T.
        let t = 1e9_f64;
        let tri = vec![pt(t,t), pt(t+1.0,t), pt(t,t+1.0)];
        let a = polygon_area(&tri);
        assert!((a - 0.5).abs() < 1e-6, "translated triangle area wrong: {a}");
    }

    #[test]
    fn area_error_small_positive() {
        // A radius-1e-8 pentagon with one vertex missing should give positive area error,
        // not zero (old cutoff 1e-14 caused zero return for small exact area).
        use std::f64::consts::PI;
        let r = 1e-8_f64;
        let exact: Vec<_> = (0..5).map(|i| pt(r * (2.0*PI*i as f64/5.0).cos(), r * (2.0*PI*i as f64/5.0).sin())).collect();
        let approx: Vec<_> = exact[..4].to_vec();
        let err = area_error(&approx, &exact);
        assert!(err > 0.1, "small-scale area error should be positive; got {err}");
    }

        #[test]
    fn area_error_zero_for_same() {
        let hull = vec![pt(0.,0.), pt(1.,0.), pt(0.5,1.)];
        assert!(area_error(&hull, &hull).abs() < 1e-10);
    }
}
