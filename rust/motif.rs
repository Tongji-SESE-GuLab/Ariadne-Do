//! Exact translational factorization of a periodic independent-atom model.
//! If x_j = x_0 + j/n on one axis with identical scattering and ADPs,
//! the sum of unit roots is n for n | h, and vanishes otherwise. This is
//! only applied to the model F and never changes observed indices or the
//! reciprocal lattice used for completeness, space-group or twin analysis.
use crate::{lattice::H, model::Model};

pub struct Motif {
    pub sites: Vec<usize>,
    pub periods: H,
    pub multiplicity: f64,
}
fn gcd(mut a: usize, mut b: usize) -> usize {
    while b != 0 {
        (a, b) = (b, a % b)
    }
    a
}
impl Motif {
    pub fn new(m: &Model, element: &[usize]) -> Self {
        let active = (0..m.images.len())
            .filter(|&i| m.atom(i).occ > 0.)
            .collect::<Vec<_>>();
        let n = active.len();
        let mut out = Self {
            sites: active,
            periods: [1; 3],
            multiplicity: 1.,
        };
        if n < 8 {
            return out;
        }
        let mut sorted = Vec::new();
        for axis in 0..3 {
            let u = (axis + 1) % 3;
            let v = (axis + 2) % 3;
            // Group by exact transverse coordinates and scattering species.
            // A generic distortion immediately yields a singleton line.
            let key = |i: usize| {
                let p = m.images[i].p;
                (p[u].to_bits(), p[v].to_bits(), element[i])
            };
            if out.sites.len() < 2 {
                break;
            }
            let first = key(out.sites[0]);
            if !out.sites[1..].iter().any(|&i| key(i) == first) {
                continue;
            }
            sorted.clone_from(&out.sites);
            sorted.sort_unstable_by(|&i, &j| {
                key(i)
                    .cmp(&key(j))
                    .then_with(|| m.images[i].p[axis].total_cmp(&m.images[j].p[axis]))
                    .then(i.cmp(&j))
            });
            let groups = || sorted.chunk_by(|&i, &j| key(i) == key(j));
            let divisor = groups().fold(0, |k, line| gcd(k, line.len()));
            if divisor <= 1 {
                continue;
            }
            let valid = |q: usize| {
                groups().all(|line| {
                    let len = line.len() / q;
                    line.iter().enumerate().skip(len).all(|(k, &i)| {
                        let j = line[k % len];
                        let delta = m.images[i].p[axis] - m.images[j].p[axis];
                        let shift = (k / len) as f64 / q as f64;
                        // Only allow floating-point conversion roundoff. Test
                        // every copy against the original, never cumulatively.
                        (delta - shift).abs() <= 8. * f64::EPSILON
                            && m.atom(i).occ == m.atom(j).occ
                            && m.images[i].u == m.images[j].u
                    })
                })
            };
            if let Some(q) = (2..=divisor).rev().find(|&q| divisor % q == 0 && valid(q)) {
                out.periods[axis] = q as i32;
                out.sites.clear();
                for line in groups() {
                    out.sites.extend_from_slice(&line[..line.len() / q])
                }
                out.multiplicity *= q as f64;
            }
        }
        debug_assert_eq!(out.sites.len() * out.multiplicity as usize, n);
        out
    }
    #[inline]
    pub fn allowed(&self, h: H) -> bool {
        self.periods == [1; 3] || (0..3).all(|j| h[j] % self.periods[j] == 0)
    }
}
