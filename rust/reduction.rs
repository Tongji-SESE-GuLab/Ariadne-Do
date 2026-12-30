//! Metric reduction in the direct basis. Transformations are always returned
//! with the reduced cell so every change can be applied to hkl and coordinates.
use crate::lattice::*;
use anyhow::{Result, bail, ensure};
use serde_json::{Value, json};

pub fn primitive(lattice: char) -> M {
    match lattice.to_ascii_uppercase() {
        'I' => M::new(-1., 1., 1., 1., -1., 1., 1., 1., -1.) / 2.,
        'F' => M::new(0., 1., 1., 1., 0., 1., 1., 1., 0.) / 2.,
        'C' => M::new(1., -1., 0., 1., 1., 0., 0., 0., 2.) / 2.,
        'A' => M::new(2., 0., 0., 0., 1., -1., 0., 1., 1.) / 2.,
        'B' => M::new(1., 0., 1., 0., 2., 0., -1., 0., 1.) / 2.,
        'R' | 'H' => M::new(2., -1., -1., 1., 1., -2., 1., 1., 1.) / 3.,
        _ => M::identity(),
    }
}
pub fn g6(a: M) -> [f64; 6] {
    let g = a.transpose() * a;
    [
        g[(0, 0)],
        g[(1, 1)],
        g[(2, 2)],
        2. * g[(1, 2)],
        2. * g[(0, 2)],
        2. * g[(0, 1)],
    ]
}
/// Niggli conditions in G6 form, following Krivy & Gruber and the
/// sign and boundary conventions of Grosse-Kunstleve, Sauter & Adams.
pub fn niggli(basis: M) -> Result<(M, M, usize)> {
    let mut u = M::identity();
    let eps = basis.determinant().abs().powf(2. / 3.) * 1e-8;
    let gt = |a: f64, b: f64| a > b + eps;
    let eq = |a: f64, b: f64| (a - b).abs() <= eps;
    for step in 1..=1000 {
        let [a, b, _, x, y, _] = g6(basis * u);
        if gt(a, b) || eq(a, b) && gt(x.abs(), y.abs()) {
            u *= M::new(0., -1., 0., -1., 0., 0., 0., 0., -1.);
        }
        let [_, b, c, _, y, z] = g6(basis * u);
        if gt(b, c) || eq(b, c) && gt(y.abs(), z.abs()) {
            u *= M::new(-1., 0., 0., 0., 0., -1., 0., -1., 0.);
            continue;
        }
        let [_, _, _, x, y, z] = g6(basis * u);
        let positive = x * y * z > 0. && [x, y, z].iter().all(|v| v.abs() > eps);
        for (s, t, w) in [(1., 1., 1.), (-1., -1., 1.), (-1., 1., -1.), (1., -1., -1.)] {
            let values = [t * w * x, s * w * y, s * t * z];
            if values
                .iter()
                .all(|v| if positive { *v > eps } else { *v <= eps })
            {
                u *= M::from_diagonal(&V::new(s, t, w));
                break;
            }
        }
        let [a, b, _, x, y, z] = g6(basis * u);
        let mut tr = M::identity();
        if gt(x.abs(), b) || eq(x, b) && gt(z, 2. * y) || eq(x, -b) && z < -eps {
            tr[(1, 2)] = -x.signum()
        } else if gt(y.abs(), a) || eq(y, a) && gt(z, 2. * x) || eq(y, -a) && z < -eps {
            tr[(0, 2)] = -y.signum()
        } else if gt(z.abs(), a) || eq(z, a) && gt(y, 2. * x) || eq(z, -a) && y < -eps {
            tr[(0, 1)] = -z.signum()
        } else if x + y + z + a + b < -eps || eq(x + y + z + a + b, 0.) && 2. * (a + y) + z > eps {
            tr[(0, 2)] = 1.;
            tr[(1, 2)] = 1.
        } else {
            ensure!(
                (u.determinant() - 1.).abs() < 1e-5,
                "non-unimodular reduction"
            );
            return Ok((basis * u, u, step));
        }
        u *= tr
    }
    bail!("Niggli reduction failed to converge")
}
pub fn reduce(c: &Cell, centering: char) -> Result<Value> {
    let p = primitive(centering);
    let (basis, u, n) = niggli(c.a * p)?;
    let reduced = Cell::from_basis(basis)?;
    let direct = p * u;
    let reciprocal = direct.transpose();
    let coord = direct.try_inverse().unwrap();
    Ok(
        json!({"input_cell":c.p,"centering":centering,"primitive_cell":Cell::from_basis(c.a*p)?.p,"niggli_cell":reduced.p,"volume_A3":reduced.volume,
        "G6_A2":g6(basis),"cycles":n,"direct_basis_right_matrix":rows(direct),"hkl_left_matrix":rows(reciprocal),"fractional_left_matrix":rows(coord),
        "convention":"A_new = A_old P, h_new = P^T h_old, x_new = P^-1 x_old"}),
    )
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn primitive_rocksalt() {
        let c = Cell::new([5.64, 5.64, 5.64, 90., 90., 90.]).unwrap();
        let v = reduce(&c, 'F').unwrap();
        assert!((v["volume_A3"].as_f64().unwrap() - c.volume / 4.).abs() < 1e-8)
    }
    #[test]
    fn invariant() {
        let c = Cell::new([22., 10., 7., 75., 105., 112.]).unwrap();
        let (b, p, _) = niggli(c.a).unwrap();
        let (again, _, _) = niggli(b).unwrap();
        for (x, y) in g6(b).iter().zip(g6(again)) {
            assert!((x - y).abs() < 1e-6)
        }
        let h = V::new(3., -2., 1.);
        assert!(
            (c.inv.transpose() * h - b.try_inverse().unwrap().transpose() * p.transpose() * h)
                .norm()
                < 1e-10
        );
    }
}
