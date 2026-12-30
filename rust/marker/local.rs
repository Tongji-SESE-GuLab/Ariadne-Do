//! Local relative intensity adjustment for paired SAD measurements.
//! Opposite reciprocal directions exchange the signs of their log ratios.
//! The query pair is always omitted from its own scale.
use super::Pair;
use crate::lattice::*;
use serde_json::{Value, json};
use std::cmp::Ordering;
use std::collections::{BTreeMap, BinaryHeap};

struct Point {
    key: H,
    q: V,
    log_ratio: f64,
}
struct Node {
    point: Point,
    axis: usize,
    left: Option<Box<Node>>,
    right: Option<Box<Node>>,
}
#[derive(PartialEq)]
struct Hit(f64, H, f64);
impl Eq for Hit {}
impl Ord for Hit {
    fn cmp(&self, b: &Self) -> Ordering {
        self.0
            .total_cmp(&b.0)
            .then(self.1.cmp(&b.1))
            .then(self.2.total_cmp(&b.2))
    }
}
impl PartialOrd for Hit {
    fn partial_cmp(&self, b: &Self) -> Option<Ordering> {
        Some(self.cmp(b))
    }
}
impl Node {
    fn build(mut values: Vec<Point>, depth: usize) -> Option<Box<Self>> {
        if values.is_empty() {
            return None;
        }
        let axis = depth % 3;
        let k = values.len() / 2;
        values.select_nth_unstable_by(k, |a, b| {
            a.q[axis].total_cmp(&b.q[axis]).then(a.key.cmp(&b.key))
        });
        let right = Self::build(values.split_off(k + 1), depth + 1);
        let point = values.pop()?;
        let left = Self::build(values, depth + 1);
        Some(Box::new(Node {
            point,
            axis,
            left,
            right,
        }))
    }
    fn near(&self, q: V, key: H, n: usize, best: &mut BinaryHeap<Hit>) {
        let d = q - self.point.q;
        let delta = d[self.axis];
        let (close, far) = if delta < 0. {
            (&self.left, &self.right)
        } else {
            (&self.right, &self.left)
        };
        if let Some(x) = close {
            x.near(q, key, n, best)
        }
        if self.point.key != key {
            best.push(Hit(d.norm_squared(), self.point.key, self.point.log_ratio));
            if best.len() > n {
                best.pop();
            }
        }
        if (best.len() < n || delta * delta <= best.peek().unwrap().0)
            && let Some(x) = far
        {
            x.near(q, key, n, best)
        }
    }
}
pub fn balance(c: &Cell, pairs: &mut BTreeMap<H, Pair>, n: usize) -> Value {
    let mut points = Vec::new();
    for (&key, v) in pairs.iter() {
        if let [Some((x, s)), Some((y, t))] = v.data
            && x > 2. * s
            && y > 2. * t
        {
            let log = (x / y).ln();
            let q = c.q(key);
            points.push(Point {
                key,
                q,
                log_ratio: log,
            });
            points.push(Point {
                key,
                q: -q,
                log_ratio: -log,
            });
        }
    }
    let mut changed = 0;
    let mut samples = 0;
    if let Some(tree) = Node::build(points, 0) {
        for (&key, v) in pairs.iter_mut() {
            let [Some((x, s)), Some((y, t))] = v.data else {
                continue;
            };
            let mut best = BinaryHeap::new();
            tree.near(c.q(key), key, 2 * n, &mut best);
            let mut used = std::collections::HashSet::new();
            let mut ratios = best
                .into_sorted_vec()
                .into_iter()
                .filter(|p| used.insert(p.1))
                .map(|p| p.2)
                .take(n)
                .collect::<Vec<_>>();
            let m = ratios.len();
            if m < 5 {
                continue;
            }
            ratios.sort_by(f64::total_cmp);
            let log = (ratios[(m - 1) / 2] + ratios[m / 2]) * 0.5;
            let k = (log * 0.5).exp();
            v.adjust = k;
            v.data = [Some((x / k, s / k)), Some((y * k, t * k))];
            changed += 1;
            samples += m;
        }
    }
    json!({"method":"leave-one-out median log I(+)/I(-) of neighbouring reciprocal ASU pairs and their sign-reversed mates above 2 sigma",
        "target":n,"adjusted":changed,"mean_neighbors":if changed>0{Some(samples as f64/changed as f64)}else{None}})
}
