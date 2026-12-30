//! Convex crystal with an interior origin. Each face i satisfies n_i·x ≤ d_i.
//! For a ray towards the source or detector, distance to the exit is the
//! minimum of (d_i − n_i·x)/(n_i·ray) over forward-facing planes. Clip
//! twice to make both distances affine, then integrate the exponential on
//! tetrahedra exactly up to floating point rounding.
use super::*;
use std::collections::BTreeMap;

#[derive(Clone, Copy)]
pub(super) struct Plane {
    pub n: V,
    pub d: f64,
}
impl Plane {
    fn distance(self, x: V) -> f64 {
        self.d - self.n.dot(&x)
    }
    fn divided(self, q: f64) -> Self {
        Self {
            n: self.n / q,
            d: self.d / q,
        }
    }
    fn exit(self, u: V) -> Option<Self> {
        let t = self.n.dot(&u);
        if t > 1e-11 {
            Some(self.divided(t))
        } else {
            None
        }
    }
}
fn centroid(v: &[V]) -> V {
    v.iter().copied().sum::<V>() / v.len() as f64
}
fn circular(v: &mut [V], n: V) {
    let c = centroid(v);
    let e = if n.x.abs() < 0.8 { V::x() } else { V::y() };
    let u = n.cross(&e).normalize();
    let w = n.cross(&u);
    let angle = |x: V| w.dot(&(x - c)).atan2(u.dot(&(x - c)));
    v.sort_by(|&x, &y| angle(x).total_cmp(&angle(y)));
}
fn unique(pts: &mut Vec<V>, p: V, eps: f64) {
    if !pts.iter().any(|&v| (v - p).norm_squared() < eps * eps) {
        pts.push(p)
    }
}
#[derive(Clone)]
pub(super) struct Poly {
    polygons: Vec<Vec<V>>,
    eps: f64,
}
impl Poly {
    fn build(planes: &[Plane]) -> Result<Self> {
        ensure!((4..=96).contains(&planes.len()), "provide 4–96 face planes");
        let scale = planes.iter().map(|p| p.d).fold(0., f64::max);
        let eps = scale * 1e-10;
        let mut vertices = Vec::new();
        for (i, a) in planes.iter().enumerate() {
            for (j, b) in planes.iter().enumerate().skip(i + 1) {
                for c in &planes[j + 1..] {
                    let area = b.n.cross(&c.n);
                    let det = a.n.dot(&area);
                    if det.abs() < 1e-11 {
                        continue;
                    }
                    let x = (a.d * area + b.d * c.n.cross(&a.n) + c.d * a.n.cross(&b.n)) / det;
                    if planes.iter().all(|p| p.distance(x) >= -eps) {
                        unique(&mut vertices, x, eps)
                    }
                }
            }
        }
        ensure!(vertices.len() >= 4, "shape is empty, flat or open");
        let mut polygons = Vec::new();
        let mut edges = BTreeMap::new();
        for face in planes {
            let mut points = vertices
                .iter()
                .copied()
                .filter(|&x| face.distance(x).abs() <= eps * 2.)
                .collect::<Vec<_>>();
            if points.len() < 3 {
                continue;
            }
            circular(&mut points, face.n);
            let ids = points
                .iter()
                .map(|p| vertices.iter().position(|v| p == v).unwrap())
                .collect::<Vec<_>>();
            for (&i, &j) in ids.iter().zip(ids.iter().cycle().skip(1)) {
                *edges.entry((i.min(j), i.max(j))).or_insert(0usize) += 1;
            }
            polygons.push(points)
        }
        ensure!(
            polygons.len() >= 4
                && edges.values().all(|&n| n == 2)
                && vertices.len() + polygons.len() == edges.len() + 2,
            "open or degenerate shape. Specify each outward normal and a positive distance from an interior origin"
        );
        Ok(Self { polygons, eps })
    }
    fn clip(&mut self, cut: Plane) {
        let mut inside = false;
        let mut outside = false;
        for &p in self.polygons.iter().flatten() {
            let t = cut.distance(p);
            inside |= t > self.eps;
            outside |= t < -self.eps;
        }
        if !outside {
            return;
        }
        if !inside {
            self.polygons.clear();
            return;
        }
        let mut rim = Vec::new();
        self.polygons.retain_mut(|face| {
            let mut next = Vec::with_capacity(face.len() + 1);
            for (&a, &b) in face.iter().zip(face.iter().cycle().skip(1)) {
                let x = cut.distance(a);
                let y = cut.distance(b);
                if x >= -self.eps {
                    next.push(a)
                }
                if x.abs() <= self.eps {
                    unique(&mut rim, a, self.eps)
                }
                if x.min(y) < -self.eps && x.max(y) > self.eps {
                    let pt = a + (b - a) * (x / (x - y));
                    next.push(pt);
                    unique(&mut rim, pt, self.eps);
                }
            }
            *face = next;
            face.len() >= 3
        });
        if rim.len() >= 3 {
            circular(&mut rim, cut.n);
            self.polygons.push(rim)
        }
    }
    fn region(&self, face: Plane, all: &[Plane]) -> Self {
        let mut piece = self.clone();
        for &other in all {
            let n = other.n - face.n;
            let d = other.d - face.d;
            let mag = n.norm();
            if mag < 1e-13 {
                if d < -self.eps {
                    piece.polygons.clear();
                    break;
                }
                continue;
            }
            piece.clip(Plane {
                n: n / mag,
                d: d / mag,
            });
            if piece.polygons.is_empty() {
                break;
            }
        }
        piece
    }
    fn integrate(&self, mut eval: impl FnMut([V; 4]) -> f64) -> (f64, f64) {
        if self.polygons.len() < 4 {
            return (0., 0.);
        }
        let center =
            self.polygons.iter().map(|f| centroid(f)).sum::<V>() / self.polygons.len() as f64;
        let mut v = 0.;
        let mut value = 0.;
        for poly in &self.polygons {
            let a = poly[0];
            for p in poly[1..].windows(2) {
                let dv = (a - center)
                    .dot(&(p[0] - center).cross(&(p[1] - center)))
                    .abs()
                    / 6.;
                if dv <= 0. {
                    continue;
                }
                v += dv;
                value += dv * eval([center, a, p[0], p[1]]);
            }
        }
        (v, value)
    }
}
/// n! times a divided difference of exp on n+1 ordered nodes. The local
/// series is the Dirichlet moment expansion in complete homogeneous
/// polynomials. It handles a constant path and repeated endpoints.
fn mean_exp(x: &[f64]) -> f64 {
    let n = x.len() - 1;
    if n == 0 {
        return x[0].exp();
    }
    let range = x[n] - x[0];
    if range < 1e-13 {
        return x[0].exp();
    }
    if range > 1. {
        return n as f64 * (mean_exp(&x[1..]) - mean_exp(&x[..n])) / range;
    }
    let mut h = [0.; 18];
    h[0] = 1.;
    for value in &x[1..] {
        let a = value - x[0];
        for k in 1..h.len() {
            h[k] += a * h[k - 1]
        }
    }
    let mut sum = 1.;
    let mut fac = 1.;
    for (k, &v) in h.iter().enumerate().skip(1) {
        fac /= (n + k) as f64;
        sum += fac * v;
        if fac * v < 1e-16 {
            break;
        }
    }
    x[0].exp() * sum
}
pub(super) struct Crystal {
    planes: Vec<Plane>,
    shape: Poly,
    pub volume: f64,
}
impl Crystal {
    pub fn new(planes: Vec<Plane>) -> Result<Self> {
        let mut active: Vec<Plane> = vec![];
        for p in planes {
            ensure!(
                p.d > 0. && p.d <= 100. && p.d.is_finite(),
                "face distances must be positive millimetres"
            );
            if let Some(old) = active.iter_mut().find(|q| (q.n - p.n).norm() < 1e-10) {
                old.d = old.d.min(p.d)
            } else {
                active.push(p)
            }
        }
        let shape = Poly::build(&active)?;
        let (volume, _) = shape.integrate(|_| 0.);
        ensure!(volume > 1e-18 && volume.is_finite(), "degenerate volume");
        Ok(Self {
            planes: active,
            shape,
            volume,
        })
    }
    pub fn geometry(&self) -> Value {
        json!({"volume_mm3":self.volume,"face_count":self.shape.polygons.len(),
            "faces":self.planes.iter().map(|p|json!({"normal":p.n.as_slice(),"distance_mm":p.d})).collect::<Vec<_>>(),
            "polygons_mm":self.shape.polygons.iter().map(|f|f.iter().map(|v|v.as_slice()).collect::<Vec<_>>()).collect::<Vec<_>>()})
    }
    pub fn transmission(
        &self,
        incident: V,
        diffracted: V,
        mu: f64,
        nodes: Option<&[(f64, f64)]>,
    ) -> Result<(f64, f64)> {
        let forward = |u: V| {
            self.planes
                .iter()
                .filter_map(|p| p.exit(u))
                .collect::<Vec<_>>()
        };
        let from = forward(-incident);
        let to = forward(diffracted);
        ensure!(
            !from.is_empty() && !to.is_empty(),
            "no intersection of crystal faces with beam"
        );
        let mut total = 0.;
        let mut value = 0.;
        if let Some(nodes) = nodes {
            let path = |x: V, planes: &[Plane]| {
                planes
                    .iter()
                    .map(|p| p.distance(x))
                    .fold(f64::INFINITY, f64::min)
                    .max(0.)
            };
            (total, value) = self.shape.integrate(|[a, b, c, d]| {
                let mut sum = 0.;
                for &(u, wu) in nodes {
                    for &(v, wv) in nodes {
                        let base = a + (b - a) * u + (c - a) * (1. - u) * v;
                        let step = (d - a) * (1. - u) * (1. - v);
                        let mut line = 0.;
                        for &(w, ww) in nodes {
                            let p = base + step * w;
                            line += ww * (-mu * (path(p, &from) + path(p, &to))).exp();
                        }
                        sum += wu * wv * line * 6. * (1. - u).powi(2) * (1. - v);
                    }
                }
                sum
            })
        } else {
            for &a in &from {
                let piece = self.shape.region(a, &from);
                if piece.polygons.is_empty() {
                    continue;
                }
                for &b in &to {
                    let part = piece.region(b, &to);
                    let (vol, num) = part.integrate(|tetra| {
                        let mut s =
                            tetra.map(|p| -mu * (a.distance(p).max(0.) + b.distance(p).max(0.)));
                        s.sort_by(f64::total_cmp);
                        mean_exp(&s)
                    });
                    total += vol;
                    value += num;
                }
            }
        }
        let delta = (total / self.volume - 1.).abs();
        ensure!(
            delta < 5e-7,
            "ray partition did not conserve crystal volume (relative error {delta:.3e})"
        );
        Ok((value / total, delta))
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn simplex_with_repeated_nodes() {
        for v in [0., 0.00001, 0.01, 0.7, 1., 10., 100., 1000.] {
            let x = [-v, -v, -v, 0.];
            let a = mean_exp(&x);
            let b = mean_exp(&[-v, 0., 0., 0.]);
            assert!(a > 0. && a <= b && b <= 1.);
            if v >= 0.7 {
                let e = (-v).exp();
                assert!((a - 3. * (2. - (v * v + 2. * v + 2.) * e) / v.powi(3)).abs() < 1e-12);
                assert!((b - 3. * (v * v - 2. * v + 2. - 2. * e) / v.powi(3)).abs() < 1e-12)
            }
        }
    }
}
