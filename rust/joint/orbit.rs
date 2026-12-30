//! Sum translational subgroups and inversion pairs analytically before
//! evaluating position and displacement derivatives. All phases use the
//! input origin. In particular, f'' remains complex under inversion.
use crate::lattice::{H, IM, Op, extinct};
use std::{collections::HashSet, f64::consts::TAU};

pub(super) struct Orbit<'a> {
    group: &'a [Op],
    pub representatives: Vec<Op>,
    pub inversion: Option<Op>,
}

impl<'a> Orbit<'a> {
    /// The model has already checked identity and closure of the operators.
    pub fn new(group: &'a [Op]) -> Self {
        let inversion = group.iter().find(|o| o.rot == -IM::identity()).copied();
        let mut seen = HashSet::new();
        let mut representatives = Vec::new();
        for &op in group {
            if !seen.insert(op.rot) {
                continue;
            }
            if inversion.is_some() {
                seen.insert(-op.rot);
            }
            representatives.push(op);
        }
        Self {
            group,
            representatives,
            inversion,
        }
    }

    /// Sum for an allowed h over the centring translations is exactly their
    /// count. An operation fixing h with a nonintegral phase forces F(h)=0.
    /// For inversion (-I,u), the paired phase sum is
    /// 2 exp(i*pi*h.u) cos(2*pi*(h.Rx+h.t) - pi*h.u).
    pub fn phase(&self, h: H) -> (f64, [f64; 2]) {
        let center = self
            .inversion
            .map_or(0., |inv| TAU * inv.phase24(h) as f64 / 48.);
        let factor = if extinct(self.group, h) {
            0.
        } else {
            (self.group.len() / self.representatives.len()) as f64
        };
        if center == 0. {
            return (center, [factor, 0.]);
        }
        let (s, c) = center.sin_cos();
        (center, [factor * c, factor * s])
    }
}

#[cfg(test)]
mod test {
    use super::*;
    use crate::lattice::{GROUPS, V, vec};

    #[test]
    fn all_settings_complex_amplitude_and_screw_absences() {
        let point = V::new(0.213251, 0.010092, 0.678955);
        let mut count = 0;
        let mut absent = 0;
        let mut shifted = 0;
        for g in GROUPS.iter() {
            let orbit = Orbit::new(&g.ops);
            assert_eq!(g.ops.len() % orbit.representatives.len(), 0);
            for h in [
                [1, 0, 0],
                [0, 2, 0],
                [0, 0, 1],
                [1, 1, 1],
                [4, 2, 2],
                [-4, 3, 1],
                [2, 2, -3],
                [6, 0, 0],
                [-2, 6, -2],
                [0, 0, 0],
            ] {
                let (center, [c, s]) = orbit.phase(h);
                if center != 0. {
                    shifted += 1
                }
                let mut direct = [0.; 2];
                let mut reduced = [0.; 2];
                let (f, b) = (7.132, 2.355);
                let (re, im) = (c * f - s * b, s * f + c * b);
                for (ops, output, real, imag, shift, paired) in [
                    (&g.ops, &mut direct, f, b, 0., false),
                    (
                        &orbit.representatives,
                        &mut reduced,
                        re,
                        im,
                        center,
                        orbit.inversion.is_some(),
                    ),
                ] {
                    for op in ops {
                        let k = vec(op.hkl(h));
                        let dw = (-0.04
                            * (0.8 * k.x * k.x
                                + 1.4 * k.y * k.y
                                + 0.67 * k.z * k.z
                                + 0.32 * k.x * k.z))
                            .exp();
                        let (mut y, x) = (TAU * vec(h).dot(&op.apply(point)) - shift).sin_cos();
                        if paired {
                            y = 0.
                        }
                        output[0] += dw * (real * x - imag * y);
                        output[1] += dw * (imag * x + real * y);
                    }
                }
                if extinct(&g.ops, h) {
                    assert_eq!(reduced, [0., 0.]);
                    absent += 1;
                }
                for j in 0..2 {
                    assert!(
                        (direct[j] - reduced[j]).abs() < 1e-10,
                        "{} {:?}: {:?} {:?}",
                        g.hm,
                        h,
                        direct,
                        reduced
                    );
                }
                count += 1;
            }
        }
        assert!(count >= 5000 && absent > 100 && shifted > 0);
    }
}
