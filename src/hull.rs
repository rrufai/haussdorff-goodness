//! Streaming convex hull -- inscribed k-gon (inner approximation).
//!
//! The approximation hull is always a subset of the exact prefix convex hull.
//! The hull is maintained as a CCW doubly-linked list of arena-indexed vertices.
//! No polar-angle BST -- CCW adjacency is tracked via prev/next pointers only.
//! Requires k >= 4: the four-extrema protection policy protects up to four
//! distinct N/S/E/W vertices; k >= 4 accommodates the worst case of all four distinct.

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

pub fn measure_label(m: Measure) -> &'static str {
    match m {
        Measure::Area      => "area",
        Measure::Height    => "height",
        Measure::Angle     => "angle",
        Measure::Beta      => "beta",
        Measure::Perimeter => "perimeter",
        Measure::Base      => "base",
    }
}

pub const ALL_MEASURES: &[Measure] = &[
    Measure::Area, Measure::Height, Measure::Angle,
    Measure::Beta, Measure::Perimeter, Measure::Base,
];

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

fn dist(a: Point, b: Point) -> f64 {
    f64::hypot(b.x - a.x, b.y - a.y)
}

fn ear_height(u: Point, v: Point, w: Point) -> f64 {
    let base = dist(u, w);
    if base < 1e-14 { return 0.0; }
    2.0 * ear_area(u, v, w) / base
}

fn ear_angle(u: Point, v: Point, w: Point) -> f64 {
    let ux = u.x - v.x; let uy = u.y - v.y;
    let wx = w.x - v.x; let wy = w.y - v.y;
    let lu = f64::hypot(ux, uy);
    let lw = f64::hypot(wx, wy);
    // Use degenerate contract: zero-length edge -> return 0 (degenerate ear, scores lowest).
    if lu == 0.0 || lw == 0.0 { return 0.0; }
    // Normalize then use atan2 for numerical stability at all scales.
    let ux = ux / lu; let uy = uy / lu;
    let wx = wx / lw; let wy = wy / lw;
    let dot = (ux * wx + uy * wy).clamp(-1.0, 1.0);
    let cross_z = ux * wy - uy * wx;
    f64::atan2(cross_z.abs(), dot)
}

// ear_beta = PI - angle (exterior turn). Small beta means flat ear, deleted first.
// Distinct from Angle: Angle deletes sharp ears (small interior angle), Beta deletes flat ears.
fn ear_beta(u: Point, v: Point, w: Point) -> f64 {
    std::f64::consts::PI - ear_angle(u, v, w)
}

fn ear_perimeter(u: Point, v: Point, w: Point) -> f64 {
    dist(u, v) + dist(v, w) + dist(u, w)
}

fn ear_base(_u: Point, _v: Point, _w: Point) -> f64 {
    dist(_u, _w)
}

fn goodness_fn(u: Point, v: Point, w: Point, m: Measure) -> f64 {
    match m {
        Measure::Area      => ear_area(u, v, w),
        Measure::Height    => ear_height(u, v, w),
        // Angle: interior apex angle; small angle (sharp ear) deleted first.
        Measure::Angle     => ear_angle(u, v, w),
        // Beta: exterior turn pi-theta; small beta (flat ear) deleted first.
        Measure::Beta      => ear_beta(u, v, w),
        Measure::Perimeter => ear_perimeter(u, v, w),
        Measure::Base      => ear_base(u, v, w),
    }
}

impl StreamingHull {
    pub fn new(k: usize, measure: Measure) -> Self {
        assert!(k >= 4, "k must be >= 4: four-extrema protection requires four distinct protected vertices");
        Self { k, measure, arena: Vec::new(), head: 0, n_hull: 0 }
    }

    /// Insert a point into the streaming hull.
    ///
    /// **Numerical domain contract (prototype).** The public hull polygon is empty
    /// until three non-collinear points have been seen. A third point is treated as
    /// collinear with the existing segment when `|cross(p0,p1,p)| <= 1e-14 * dist(p0,p1)^2`,
    /// i.e. the perpendicular height satisfies `h/L <= 1e-14`. Points in this regime
    /// extend the segment endpoints but do not initialize a triangle, so
    /// `hull_vertices()` returns `[]`. This `h/L` ratio is scale-invariant: uniform scaling
    /// of coordinates does not change it. Treat the empty pre-initialization output as a
    /// documented limitation of the prototype rather than an exact every-prefix model.
    pub fn insert(&mut self, p: Point) {
        // Bootstrap state machine: empty -> point -> segment -> triangle.
        // O(1) work per arrival; no collinear triple scan.
        if self.n_hull == 0 {
            let n = self.arena.len();
            if n == 0 {
                self.arena.push(Vertex { pt: p, goodness: 0.0, prev: 0, next: 0, alive: true, protected: false });
                return;
            } else if n == 1 {
                let p0 = self.arena[0].pt;
                if (p0.x - p.x).abs() < 1e-14 && (p0.y - p.y).abs() < 1e-14 { return; }
                self.arena.push(Vertex { pt: p, goodness: 0.0, prev: 0, next: 0, alive: true, protected: false });
                return;
            } else {
                // Segment state: arena[0]=seg_start, arena[1]=seg_end
                let p0 = self.arena[0].pt;
                let p1 = self.arena[1].pt;
                let seg_len = dist(p0, p1);
                if seg_len < 1e-14 {
                    // Degenerate: replace far endpoint
                    if dist(p0, p) > dist(p0, p1) { self.arena[1].pt = p; }
                    return;
                }
                let c = cross(p0, p1, p);
                let rel_tol = 1e-14 * seg_len * seg_len;  // height > 1e-14 * seg_len
                if c.abs() <= rel_tol {
                    // Collinear: extend segment if p falls outside current endpoints
                    let dx = p1.x - p0.x; let dy = p1.y - p0.y;
                    let t = ((p.x - p0.x) * dx + (p.y - p0.y) * dy) / (seg_len * seg_len);
                    if t < 0.0 { self.arena[0].pt = p; }
                    else if t > 1.0 { self.arena[1].pt = p; }
                    return;
                }
                // Non-collinear: form triangle, ensuring CCW
                let tp0 = p0; let tp1 = p1; let tp2 = p;
                self.arena.clear();
                let (a, b, c_pt) = if cross(tp0, tp1, tp2) > 0.0 {
                    (tp0, tp1, tp2)
                } else {
                    (tp0, tp2, tp1)
                };
                for &pt in &[a, b, c_pt] {
                    self.arena.push(Vertex { pt, goodness: 0.0, prev: 0, next: 0, alive: true, protected: false });
                }
                self.init_triangle();
                return;
            }
        }

        // Once bootstrapped, process every point normally
        if self.is_inside(p) { return; }

        self.expand(p);
        // Refresh extrema protection BEFORE pruning so a newly inserted extremum
        // cannot be selected for deletion. The reviewer's witness (see test below)
        // shows that calling update_extrema() only after delete_min allows the new
        // North vertex to be deleted instead of a genuine interior candidate.
        self.update_extrema();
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
            let a = self.arena[cur].pt;
            let b = self.arena[nxt].pt;
            // Translation-invariant tolerance: cross(a,b,p) has units length^2.
            // edge_len^2 is the natural unit; this is independent of absolute coordinates.
            let edge_len = dist(a, b);
            let tol = 1e-10 * edge_len * edge_len;
            if cross(a, b, p) < -tol {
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
        for &k in &[4usize, 7, 20] {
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

    #[test]
    fn protection_before_pruning_regression() {
        // Reviewer witness: inserting a new North extremum must NOT delete it.
        // With k=5, all five initial vertices are hull vertices (N,E,S,W,q all on hull).
        // Inserting p=(0.1, 1.0005) makes p the new unique North extremum.
        // Before the fix, update_extrema() ran after delete_min(), so p was not protected
        // and was deleted. After the fix, p is protected before any candidate is selected;
        // the unprotected vertex with the smallest eligible height is deleted instead.
        let n  = Point::new( 0.0,    1.0   );
        let e  = Point::new( 1.0,    0.99  );
        let s  = Point::new( 0.0,   -1.0   );
        let w  = Point::new(-1.0,    0.99  );
        let q  = Point::new( 0.9,   -0.4   );
        let p  = Point::new( 0.1,    1.0005);

        let mut sh = StreamingHull::new(5, Measure::Height);
        for &pt in &[n, e, s, w, q] { sh.insert(pt); }
        sh.insert(p);

        let verts = sh.hull_vertices();
        // p must be retained — it is the strict North extremum of all 6 seen points.
        let max_y = verts.iter().map(|v| v.y).fold(f64::NEG_INFINITY, f64::max);
        assert!(
            (max_y - 1.0005).abs() < 1e-9,
            "North extremum p=(0.1,1.0005) was deleted; retained max_y={max_y:.6}"
        );
    }


    #[test]
    fn score_definitions() {
        // u=(-1,0), v=(0,0), w=(1,1): interior angle = 3*PI/4, exterior turn = PI/4.
        // Tests the goodness_fn dispatcher, not just the helpers, so the previous bug
        // of routing both Angle and Beta to ear_beta would be caught here.
        let u = Point::new(-1.0, 0.0);
        let v = Point::new( 0.0, 0.0);
        let w = Point::new( 1.0, 1.0);
        let angle = goodness_fn(u, v, w, Measure::Angle);
        let beta  = goodness_fn(u, v, w, Measure::Beta);
        let pi4 = std::f64::consts::FRAC_PI_4;
        assert!((angle - 3.0 * pi4).abs() < 1e-10, "Angle should be 3*PI/4, got {angle}");
        assert!((beta  -       pi4).abs() < 1e-10, "Beta should be PI/4, got {beta}");
        assert!((angle - beta).abs() > 0.1, "Angle and Beta must be distinct scores");
    }

    #[test]
    #[should_panic(expected = "k must be >= 4")]
    fn k3_panics() {
        StreamingHull::new(3, Measure::Area);
    }


    #[test]
    fn startup_thin_triangle_not_discarded() {
        // (0,0),(1,0),(0,1e-11): height=1e-11, should NOT be discarded by relative threshold.
        let mut sh = StreamingHull::new(4, Measure::Area);
        sh.insert(Point::new(0.0, 0.0));
        sh.insert(Point::new(1.0, 0.0));
        sh.insert(Point::new(0.0, 1e-11));
        let verts = sh.hull_vertices();
        assert_eq!(verts.len(), 3, "thin triangle must initialize (not discarded); len={}", verts.len());
    }

    #[test]
    fn ear_angle_small_scale() {
        // u=(-s,0), v=(0,0), w=(s,s), s=1e-8: interior angle = 3pi/4, beta = pi/4.
        // The old acos(dot/mag) implementation returned 0 for both when s=1e-8.
        let s = 1e-8_f64;
        let u = Point::new(-s, 0.0);
        let v = Point::new( 0.0, 0.0);
        let w = Point::new(  s,   s);
        let angle = goodness_fn(u, v, w, Measure::Angle);
        let beta  = goodness_fn(u, v, w, Measure::Beta);
        let expected_angle = 3.0 * std::f64::consts::PI / 4.0;
        let expected_beta  = std::f64::consts::PI / 4.0;
        assert!((angle - expected_angle).abs() < 1e-10,
            "Angle at s=1e-8 wrong: got {angle}, expected {expected_angle}");
        assert!((beta  - expected_beta ).abs() < 1e-10,
            "Beta at s=1e-8 wrong: got {beta}, expected {expected_beta}");
        // Also verify hull initialization (separate concern from the score value).
        let mut sh = StreamingHull::new(4, Measure::Angle);
        sh.insert(u); sh.insert(v); sh.insert(w);
        assert_eq!(sh.hull_vertices().len(), 3, "small-scale angle triangle must initialize");
    }

    #[test]
    fn startup_long_collinear_prefix_o1_work() {
        // A long collinear prefix must not cause O(N^4) work.
        // Passes if it terminates in reasonable time (the state machine is O(1)/step).
        let mut sh = StreamingHull::new(4, Measure::Area);
        for i in 0..200 {
            sh.insert(Point::new(i as f64, 0.0));
        }
        // Still no triangle yet — hull is empty during collinear startup
        assert_eq!(sh.hull_vertices().len(), 0);
        // Now add a non-collinear point
        sh.insert(Point::new(0.0, 1.0));
        let verts = sh.hull_vertices();
        assert!(verts.len() >= 3, "expected triangle after first non-collinear point");
        // The segment spans [0,0]->[199,0]; after triangle init the max-x vertex = 199
        let max_x = verts.iter().map(|v| v.x).fold(f64::NEG_INFINITY, f64::max);
        assert!(max_x >= 198.9, "segment far endpoint should be preserved; max_x={max_x}");
    }

    #[test]
    fn translation_invariant_containment() {
        // With T=1e12, exterior point p=(T+10,T) must be classified exterior.
        // The old max_coord predicate failed: tol >> |cross|.
        let t = 1e12_f64;
        let mut sh = StreamingHull::new(4, Measure::Area);
        for &(x, y) in &[(t, t), (t + 1.0, t), (t, t + 1.0), (t - 1.0, t)] {
            sh.insert(Point::new(x, y));
        }
        sh.insert(Point::new(t + 10.0, t)); // exterior East point
        let verts = sh.hull_vertices();
        let max_x = verts.iter().map(|v| v.x).fold(f64::NEG_INFINITY, f64::max);
        assert!((max_x - (t + 10.0)).abs() < 1.0,
            "translated exterior point incorrectly classified as interior; max_x={max_x:.0}");
    }

    #[test]
    fn collinear_startup_no_silent_loss() {
        // Reviewer witness: (0,0),(1,0),(2,0) are collinear; (3,0),(0,1) are subsequent.
        // The fourth point (3,0) must NOT be lost due to degenerate triangle startup.
        let mut sh = StreamingHull::new(4, Measure::Area);
        for &(x, y) in &[(0.0,0.0),(1.0,0.0),(2.0,0.0),(3.0,0.0),(0.0,1.0)] {
            sh.insert(Point::new(x, y));
        }
        let verts = sh.hull_vertices();
        // Exact hull of these 5 points is a triangle: (0,0),(3,0),(0,1).
        // The area should be 1.5; losing (3,0) gives area 1.0.
        let area = crate::metrics::polygon_area(&verts);
        assert!(area > 1.4, "collinear startup lost a point; area={area:.4}");
    }

    #[test]
    fn scale_invariant_containment() {
        // Reviewer witness: small-scale triangle, exterior point ignored due to fixed tol.
        // (0,0),(1e-6,0),(0,1e-6) form a triangle; (1e-5,0) is exterior East.
        let mut sh = StreamingHull::new(4, Measure::Area);
        for &(x, y) in &[(0.0,0.0),(1e-6,0.0),(0.0,1e-6)] {
            sh.insert(Point::new(x, y));
        }
        sh.insert(Point::new(1e-5, 0.0));
        // (1e-5,0) is strictly outside and should be retained as East extremum
        let verts = sh.hull_vertices();
        let max_x = verts.iter().map(|v| v.x).fold(f64::NEG_INFINITY, f64::max);
        assert!((max_x - 1e-5).abs() < 1e-15,
            "East extremum 1e-5 was incorrectly classified as interior; max_x={max_x:.2e}");
    }

}
