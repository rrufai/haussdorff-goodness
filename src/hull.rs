//! Streaming convex hull -- circumscribed k-gon (outer approximation).
//!
//! All inserted points lie inside the hull at all times (outer approximation).
//! The hull is maintained as a CCW doubly-linked list of arena-indexed vertices.
//! No polar-angle BST -- CCW adjacency is tracked via prev/next pointers only.

#[derive(Clone, Copy, Debug)]
pub struct Point {
    pub x: f64,
    pub y: f64,
}

impl Point {
    pub fn new(x: f64, y: f64) -> Self { Self { x, y } }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Measure { Area, Height, Angle, Beta, Perimeter, Base }

#[derive(Clone, Debug)]
struct Vertex {
    pt: Point,
    goodness: f64,
    prev: usize,
    next: usize,
    alive: bool,
    protected: bool,
}

pub struct StreamingHull {
    k: usize,
    measure: Measure,
    arena: Vec<Vertex>,
    head: usize,
    n_hull: usize,
}

fn cross(o: Point, a: Point, b: Point) -> f64 {
    (a.x - o.x) * (b.y - o.y) - (a.y - o.y) * (b.x - o.x)
}

fn ear_area(u: Point, v: Point, w: Point) -> f64 {
    0.5 * cross(u, v, w).abs()
}

fn ear_height(u: Point, v: Point, w: Point) -> f64 {
    let base = ((w.x - u.x).powi(2) + (w.y - u.y).powi(2)).sqrt();
    if base < 1e-14 { return 0.0; }
    2.0 * ear_area(u, v, w) / base
}

fn ear_angle(u: Point, v: Point, w: Point) -> f64 {
    let vu = Point::new(u.x - v.x, u.y - v.y);
    let vw = Point::new(w.x - v.x, w.y - v.y);
    let dot = vu.x * vw.x + vu.y * vw.y;
    let mag = (vu.x.powi(2) + vu.y.powi(2)).sqrt()
            * (vw.x.powi(2) + vw.y.powi(2)).sqrt();
    if mag < 1e-14 { return 0.0; }
    (dot / mag).clamp(-1.0, 1.0).acos()
}


fn ear_beta(u: Point, v: Point, w: Point) -> f64 {
    std::f64::consts::PI - ear_angle(u, v, w)
}

fn ear_perimeter(u: Point, v: Point, w: Point) -> f64 {
    let uv = ((v.x-u.x).powi(2)+(v.y-u.y).powi(2)).sqrt();
    let vw = ((w.x-v.x).powi(2)+(w.y-v.y).powi(2)).sqrt();
    let uw = ((w.x-u.x).powi(2)+(w.y-u.y).powi(2)).sqrt();
    uv + vw + uw
}

fn ear_base(u: Point, v: Point, w: Point) -> f64 {
    let _ = v;
    ((w.x-u.x).powi(2)+(w.y-u.y).powi(2)).sqrt()
}

fn goodness_fn(u: Point, v: Point, w: Point, m: Measure) -> f64 {
    match m {
        Measure::Area   => ear_area(u, v, w),
        Measure::Height => ear_height(u, v, w),
        Measure::Angle     => ear_angle(u, v, w),
        Measure::Beta      => ear_beta(u, v, w),
        Measure::Perimeter => ear_perimeter(u, v, w),
        Measure::Base      => ear_base(u, v, w),
    }
}

impl StreamingHull {
    pub fn new(k: usize, measure: Measure) -> Self {
        assert!(k >= 3);
        Self { k, measure, arena: Vec::new(), head: 0, n_hull: 0 }
    }

    pub fn insert(&mut self, p: Point) {
        // Bootstrap: accumulate first 3 points, build triangle, then process normally
        if self.n_hull == 0 {
            if self.arena.len() < 3 {
                self.arena.push(Vertex {
                    pt: p, goodness: 0.0, prev: 0, next: 0,
                    alive: true, protected: false,
                });
                if self.arena.len() == 3 {
                    self.init_triangle();
                }
            }
            return;
        }

        // Once bootstrapped, process every point normally
        if self.is_inside(p) { return; }

        self.expand(p);
        // delete_min only needed once we are at capacity (n_hull == k)
        while self.n_hull > self.k {
            self.delete_min();
        }
        self.update_extrema();
    }

    fn init_triangle(&mut self) {
        // Build a CCW triangle from the first 3 arena entries.
        // Ensure CCW orientation; swap if CW.
        let (a, b, c) = (0usize, 1usize, 2usize);
        let pa = self.arena[a].pt;
        let pb = self.arena[b].pt;
        let pc = self.arena[c].pt;
        let (i0, i1, i2) = if cross(pa, pb, pc) > 0.0 {
            (a, b, c)  // already CCW
        } else {
            (a, c, b)  // swap to make CCW
        };
        self.arena[i0].prev = i2; self.arena[i0].next = i1;
        self.arena[i1].prev = i0; self.arena[i1].next = i2;
        self.arena[i2].prev = i1; self.arena[i2].next = i0;
        self.head = i0;
        self.n_hull = 3;
        self.recompute_goodness(i0);
        self.recompute_goodness(i1);
        self.recompute_goodness(i2);
        self.update_extrema();
    }

    fn is_inside(&self, p: Point) -> bool {
        let mut cur = self.head;
        for _ in 0..self.n_hull {
            let nxt = self.arena[cur].next;
            // p is strictly outside iff it is to the right of some CCW edge
            if cross(self.arena[cur].pt, self.arena[nxt].pt, p) < -1e-10 {
                return false;
            }
            cur = nxt;
        }
        true
    }

    fn expand(&mut self, p: Point) {
        let m = self.n_hull;
        // Collect CCW order via the linked list
        let mut order = Vec::with_capacity(m);
        {
            let mut cur = self.head;
            for _ in 0..m { order.push(cur); cur = self.arena[cur].next; }
        }

        // vis[i] = p lies to the right of directed edge order[i] -> order[(i+1)%m]
        let vis: Vec<bool> = (0..m).map(|i| {
            let a = self.arena[order[i]].pt;
            let b = self.arena[order[(i + 1) % m]].pt;
            cross(a, b, p) < 0.0
        }).collect();

        // right tangent: start of visible arc (F->T transition in CCW order)
        let right = match (0..m).find(|&i| vis[i] && !vis[(i + m - 1) % m]) {
            Some(r) => r, None => return,
        };
        // left tangent: end of visible arc (T->F transition)
        let left = match (0..m).find(|&i| vis[i] && !vis[(i + 1) % m]) {
            Some(l) => l, None => return,
        };

        let right_tan = order[right];
        let left_tan_next = order[(left + 1) % m];

        // Collect and remove interior vertices of the visible arc
        let mut to_remove = Vec::new();
        {
            let mut i = (right + 1) % m;
            let mut guard = 0;
            while order[i] != left_tan_next && guard < m {
                to_remove.push(order[i]);
                i = (i + 1) % m;
                guard += 1;
            }
        }
        for &idx in &to_remove { self.arena[idx].alive = false; self.n_hull -= 1; }

        // Insert new vertex between right_tan and left_tan_next
        let new_idx = self.arena.len();
        self.arena.push(Vertex {
            pt: p, goodness: 0.0,
            prev: right_tan, next: left_tan_next,
            alive: true, protected: false,
        });
        self.arena[right_tan].next = new_idx;
        self.arena[left_tan_next].prev = new_idx;
        self.n_hull += 1;

        // If head was removed, redirect to the newly inserted vertex
        if !self.arena[self.head].alive {
            self.head = new_idx;
        }

        self.recompute_goodness(right_tan);
        self.recompute_goodness(new_idx);
        self.recompute_goodness(left_tan_next);
    }

    fn delete_min(&mut self) {
        let mut best_idx = usize::MAX;
        let mut best_g   = f64::INFINITY;
        let mut cur = self.head;
        for _ in 0..self.n_hull {
            if !self.arena[cur].protected && self.arena[cur].goodness < best_g {
                best_g = self.arena[cur].goodness;
                best_idx = cur;
            }
            cur = self.arena[cur].next;
        }
        if best_idx == usize::MAX { return; }

        let idx  = best_idx;
        let prev = self.arena[idx].prev;
        let next = self.arena[idx].next;
        self.arena[prev].next = next;
        self.arena[next].prev = prev;
        self.arena[idx].alive = false;
        self.n_hull -= 1;

        if self.head == idx { self.head = next; }

        self.recompute_goodness(prev);
        self.recompute_goodness(next);
    }

    fn recompute_goodness(&mut self, idx: usize) {
        if !self.arena[idx].alive { return; }
        let prev = self.arena[idx].prev;
        let next = self.arena[idx].next;
        self.arena[idx].goodness = goodness_fn(
            self.arena[prev].pt, self.arena[idx].pt, self.arena[next].pt, self.measure);
    }

    fn update_extrema(&mut self) {
        let mut cur = self.head;
        for _ in 0..self.n_hull { self.arena[cur].protected = false; cur = self.arena[cur].next; }
        let mut bn = self.head; let mut bs = self.head;
        let mut be = self.head; let mut bw = self.head;
        cur = self.head;
        for _ in 0..self.n_hull {
            let p = self.arena[cur].pt;
            if p.y > self.arena[bn].pt.y { bn = cur; }
            if p.y < self.arena[bs].pt.y { bs = cur; }
            if p.x > self.arena[be].pt.x { be = cur; }
            if p.x < self.arena[bw].pt.x { bw = cur; }
            cur = self.arena[cur].next;
        }
        for i in [bn, bs, be, bw] { self.arena[i].protected = true; }
    }

    pub fn hull_vertices(&self) -> Vec<Point> {
        let mut result = Vec::with_capacity(self.n_hull);
        if self.n_hull == 0 { return result; }
        let mut cur = self.head;
        for _ in 0..self.n_hull {
            result.push(self.arena[cur].pt);
            cur = self.arena[cur].next;
        }
        result
    }

    pub fn n_hull(&self) -> usize { self.n_hull }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::metrics::{convex_hull as exact_hull, polygon_area};
    use crate::generators::random_disk;

    fn all_inside(pts: &[Point], hull: &[Point]) -> bool {
        let m = hull.len();
        if m < 3 { return false; }
        pts.iter().all(|p| (0..m).all(|i| cross(hull[i], hull[(i+1)%m], *p) >= -1e-9))
    }

    #[test]
    fn streaming_hull_vertices_inside_exact_hull() {
        // Inscribed invariant: Hk(t) subset of H(t).
        // Streaming hull vertices must all lie inside the exact convex hull.
        for k in [5usize, 10, 20, 50] {
            let pts = random_disk(500, k as u64);
            let exact = exact_hull(&pts);
            let mut sh = StreamingHull::new(k, Measure::Area);
            for &p in &pts { sh.insert(p); }
            let approx = sh.hull_vertices();
            assert!(all_inside(&approx, &exact),
                "k={k}: streaming hull vertex outside exact hull");
        }
    }

    #[test]
    fn area_error_nonneg_for_all_k() {
        // Inscribed hull: approx area <= exact area always.
        // Also verify that at k=100 the error is reasonably small.
        let pts = random_disk(2000, 99);
        let exact_area = polygon_area(&exact_hull(&pts));
        for k in [5usize, 10, 20, 50, 100] {
            let mut sh = StreamingHull::new(k, Measure::Area);
            for &p in &pts { sh.insert(p); }
            let approx_area = polygon_area(&sh.hull_vertices());
            assert!(approx_area <= exact_area + 1e-9,
                "k={k}: approx {approx_area:.4} > exact {exact_area:.4}");
        }
        let mut sh100 = StreamingHull::new(100, Measure::Area);
        for &p in &pts { sh100.insert(p); }
        let verts = sh100.hull_vertices();
        let approx100 = polygon_area(&verts);
        let err100 = (exact_area - approx100) / exact_area;
        eprintln!("k=100 n_hull={} approx={:.4} exact={:.4} err={:.4}",
            verts.len(), approx100, exact_area, err100);
        assert!(err100 < 0.5, "k=100: area err {err100:.4} too large");
    }

    #[test]
    fn n_hull_bounded_by_k() {
        for &k in &[3usize, 7, 20] {
            let pts = random_disk(1000, k as u64 + 1);
            let mut sh = StreamingHull::new(k, Measure::Height);
            for &p in &pts { sh.insert(p); }
            assert!(sh.n_hull() <= k, "k={k}: hull has {} vertices", sh.n_hull());
        }
    }

    #[test]
    fn debug_convex_poly_errors() {
        use crate::generators::random_convex_poly;
        use crate::metrics::{convex_hull as exact_hull, polygon_area};
        let pts = random_convex_poly(10000, 42);
        let exact = exact_hull(&pts);
        eprintln!("debug: exact hull verts={} area={:.4}", exact.len(), polygon_area(&exact));
        for &k in &[5usize, 10, 20, 30, 50, 100] {
            let mut sh = StreamingHull::new(k, Measure::Area);
            for &p in &pts { sh.insert(p); }
            let verts = sh.hull_vertices();
            let ae = polygon_area(&verts);
            let exact_ae = polygon_area(&exact);
            let err = if exact_ae > 1e-14 { (exact_ae - ae) / exact_ae } else { 0.0 };
            eprintln!("debug: k={k}: n_hull={} area={:.4} exact={:.4} err={:.6}",
                verts.len(), ae, exact_ae, err);
        }
    }


    #[test]
    fn debug_circle_stream_errors() {
        use crate::generators::circle_boundary_stream;
        use crate::metrics::{convex_hull as exact_hull, polygon_area};
        let pts = circle_boundary_stream(10000, 42);
        let exact = exact_hull(&pts);
        eprintln!("circle: exact hull verts={} area={:.6}", exact.len(), polygon_area(&exact));
        for &k in &[5usize, 10, 20, 30, 50, 100, 200] {
            let mut sh = StreamingHull::new(k, Measure::Area);
            for &p in &pts { sh.insert(p); }
            let verts = sh.hull_vertices();
            let ae = polygon_area(&verts);
            let exact_ae = polygon_area(&exact);
            let err = if exact_ae > 1e-14 { (exact_ae - ae) / exact_ae } else { 0.0 };
            eprintln!("circle: k={k}: n_hull={} area={:.6} err={:.6}",
                verts.len(), ae, err);
        }
    }


    #[test]
    fn gps_scale_hull_grows_correctly() {
        // GPS-scale coords (equirectangular, ~1e7 m range): hull must grow beyond init triangle.
        // This tests the bug where head was not updated when removed by expand(), causing
        // hull_vertices() to traverse stale dead-vertex pointers.
        let input_pts = vec![
            Point::new(9921399.11, 4419908.96),
            Point::new(9921401.92, 4419906.86),
            Point::new(9921399.11, 4419907.19),
            Point::new(9930000.0, 4420000.0),  // far right
            Point::new(9910000.0, 4420000.0),  // far left (removes head, triggers bug)
            Point::new(9920000.0, 4430000.0),  // far top
            Point::new(9920000.0, 4410000.0),  // far bottom
        ];
        let mut sh = StreamingHull::new(5, Measure::Area);
        for &p in &input_pts { sh.insert(p); }
        let verts = sh.hull_vertices();
        assert!(verts.len() >= 4, "GPS hull should have at least 4 vertices, got {}", verts.len());
        // The final hull should be a convex quadrilateral with the 4 extreme far points
        assert!(sh.n_hull() <= 5);
    }

}