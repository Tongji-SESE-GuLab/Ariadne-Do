//! Localize a suspect hydrogen-bond symmetry code by simultaneously
//! checking the donor, H and acceptor geometry in one Cartesian frame.
use super::*;
use crate::cif::number;

#[derive(Clone)]
struct Test {
    v: f64,
    tol: f64,
    half: f64,
    limit: f64,
}
impl Test {
    fn new(s: &str, base: f64, max: f64) -> Option<Self> {
        let v = number(s);
        if !v.is_finite() {
            return None;
        }
        let decimals = s
            .split('(')
            .next()?
            .split_once('.')
            .map_or(0, |x| x.1.len())
            .min(9);
        let half = 0.5 * 10f64.powi(-(decimals as i32));
        let tol = (3. * su(s)).max(half + base).min(max);
        Some(Self {
            v,
            tol,
            half: half.max(3. * su(s)),
            limit: max,
        })
    }
    fn fits(&self, x: f64) -> bool {
        x.is_finite() && (self.v - x).abs() <= self.tol
    }
    fn uncertainty(&self, sigma: f64) -> f64 {
        self.tol.max(3. * sigma).min(self.limit)
    }
    fn interval(&self) -> [f64; 2] {
        [self.v - self.half, self.v + self.half]
    }
}
/// For obtuse angles the law of cosines increases monotonically in each
/// leg and in the angle. For acute angles the constrained minimum can
/// also lie on one of the four edges of the length rectangle.
fn closure(dh: &Test, ha: &Test, da: &Test, angle: &Test) -> (bool, Value) {
    let [x, y] = dh.interval().map(|d| d.max(0.));
    let [u, v] = ha.interval().map(|d| d.max(0.));
    let [lo, hi] = angle
        .interval()
        .map(|d| d.clamp(0., 180.).to_radians().cos());
    let distance = |a: f64, b: f64, c: f64| (a * a + b * b - 2. * a * b * c).max(0.).sqrt();
    let mut min = f64::INFINITY;
    let mut max = 0.0_f64;
    for a in [x, y] {
        min = min.min(distance(a, (a * lo).clamp(u, v), lo));
        for b in [u, v] {
            min = min.min(distance((b * lo).clamp(x, y), b, lo));
            max = max.max(distance(a, b, hi));
        }
    }
    let implied = distance(dh.v, ha.v, angle.v.to_radians().cos());
    let [lower, upper] = da.interval();
    let consistent = lower <= max + 1e-9 && upper >= min - 1e-9;
    (
        consistent,
        json!({"compatible":consistent,"implied_DA_A":implied,"residual_A":da.v-implied,
        "implied_DA_interval_A":[min,max],"reported_DA_interval_A":[lower,upper],
        "allowance":"greater of half a displayed unit and three reported standard uncertainties for each quantity"}),
    )
}
pub(super) fn analyze(m: &Model, b: &Block, i: usize, sigma: &Uncertainties) -> Option<Value> {
    let label = |k: &str| b.row(&format!("geom_hbond_atom_site_label_{k}"), i);
    let sym = |k: &str| b.row(&format!("geom_hbond_site_symmetry_{k}"), i);
    let value = |k: &str| b.row(&format!("geom_hbond_{k}"), i);
    let dp = point(m, b, label("d"), sym("d")).ok()?;
    let hp = point(m, b, label("h"), sym("h")).ok()?;
    let (d, h) = (dp.frac, hp.frac);
    let site = m.atom_id(label("a")).ok()?;
    let a = m.atoms[site].p;
    let dh = m.c.a * (d - h);
    let lengths = Test::new(value("distance_ha"), 0.01, 0.08)?;
    let span = Test::new(value("distance_da"), 0.01, 0.08)?;
    let angles = Test::new(value("angle_dha"), 0.6, 5.)?;
    if !(0.5..=5.).contains(&lengths.v)
        || !(1.0..=6.).contains(&span.v)
        || !(0.0..=180.).contains(&angles.v)
        || !(0.45..=2.1).contains(&dh.norm())
        || !dh.norm().is_finite()
    {
        return None;
    }
    let donor = Test::new(value("distance_dh"), 0.01, 0.08);
    let (consistent, triangle) = donor.as_ref().map_or((true, Value::Null), |t| {
        closure(t, &lengths, &span, &angles)
    });
    let donor_fits = donor.as_ref().is_none_or(|t| t.fits(dh.norm()));
    let (ops, ids) = if b.has("space_group_symop_operation_xyz") {
        ("space_group_symop_operation_xyz", "space_group_symop_id")
    } else {
        ("symmetry_equiv_pos_as_xyz", "symmetry_equiv_pos_site_id")
    };
    let explicit = b.has(ops);
    let n = if explicit {
        b.col(ops).len()
    } else {
        m.ops.len()
    };
    let mut positions: Vec<V> = Vec::new();
    let mut hits = Vec::new();
    if n == 0 || n > 384 || m.c.recip.max() * (span.v + span.limit) > 12. {
        return None;
    }
    let count_ops = if donor_fits && consistent { n } else { 0 };
    for j in 0..count_ops {
        let id = if b.has(ids) {
            b.row(ids, j).to_string()
        } else {
            (j + 1).to_string()
        };
        if id.is_empty() || !id.bytes().all(|v| v.is_ascii_digit()) {
            continue;
        }
        let op = if explicit {
            Op::raw(b.row(ops, j)).ok()?
        } else {
            m.ops[j]
        };
        let p = op.apply(a);
        m.c.shifts(p-d,span.v+span.limit,|t,da,r|{
            if (span.v-r).abs()>span.limit||!t.into_iter().all(|k|(-5..=4).contains(&k)){return}
            let q=p+vec(t);
            let ha=da+dh;
            let ang=angle(dh,ha);
            if (lengths.v-ha.norm()).abs()>lengths.limit||!ang.is_finite()||(angles.v-ang).abs()>angles.limit{return}
            let ap=Point{site,rotation:op.rot,frac:q};
            let su=|pts:&[Point]|sigma.geometry(pts).map(|s|s.total[0]).filter(|v|v.is_finite());
            let sa=su(&[dp,ap]);let sh=su(&[hp,ap]);let st=su(&[dp,hp,ap]);
            if (span.v-r).abs()>span.uncertainty(sa.unwrap_or(0.))||
                (lengths.v-ha.norm()).abs()>lengths.uncertainty(sh.unwrap_or(0.))||
                (angles.v-ang).abs()>angles.uncertainty(st.unwrap_or(0.)){return}
            if positions.iter().any(|&x|(m.c.a*(x-q)).norm()<0.0001){return}
            positions.push(q);
            let code=format!("{}_{}{}{}",id,t[0]+5,t[1]+5,t[2]+5);
            if hits.len()<12{
                hits.push(json!({"code":code,"operator":op.xyz(),"translation":t,"acceptor_frac":q.as_slice(),
                    "DA_A":r,"HA_A":ha.norm(),"DHA_deg":ang,"DA_su_A":sa,"HA_su_A":sh,"DHA_su_deg":st,
                    "operation_line":b.source_line(ops,j)}))
            }
        })
    }
    let count = positions.len();
    let status = if !consistent {
        "inconsistent_geometry"
    } else if !donor_fits {
        "check_donor"
    } else if count == 0 {
        "no_fit"
    } else if count > 1 {
        "ambiguous"
    } else if explicit {
        "single_image"
    } else {
        "inferred_operator_order"
    };
    Some(
        json!({"table":"_geom_hbond","row":i+1,"field":"_geom_hbond_site_symmetry_A",
        "cif_line":b.source_line("geom_hbond_site_symmetry_a",i),"labels":[label("d"),label("h"),label("a")],
        "input":sym("a"),"status":status,"applied":false,"matching_images":count,"candidates":hits,
        "reported":{"HA_A":lengths.v,"DA_A":span.v,"DHA_deg":angles.v},
        "closure":triangle,"base_tolerances":{"HA_A":lengths.tol,"DA_A":span.tol,"DHA_deg":angles.tol},
        "candidate_tolerance":"max(base, 3 propagated s.u.) capped at 0.08 A and 5 degrees"}),
    )
}
