//! Check the metric in the identified setting, including R axes and each
//! choice of monoclinic unique axis. Do this before rejecting an incompatible
//! metric so a damaged CIF can still be repaired from the reported fields.
use super::*;

fn fixed_angles(g: &SpaceGroup) -> [Option<f64>; 3] {
    match g.system.as_str() {
        "cubic" | "tetragonal" | "orthorhombic" => [Some(90.); 3],
        "trigonal" if g.hm.ends_with(":R") => [None; 3],
        "trigonal" | "hexagonal" => [Some(90.), Some(90.), Some(120.)],
        "monoclinic" => std::array::from_fn(|i| {
            // A rotation changing just one of two axis signs forces their
            // metric cross term to zero, independently of the letter setting.
            let (j, k) = ((i + 1) % 3, (i + 2) % 3);
            g.ops
                .iter()
                .any(|op| {
                    let diagonal = |p| (0..3).all(|q| q == p || op.rot[(q, p)] == 0);
                    diagonal(j) && diagonal(k) && op.rot[(j, j)] * op.rot[(k, k)] == -1
                })
                .then_some(90.)
        }),
        _ => [None; 3],
    }
}

pub(crate) fn metric(g: &SpaceGroup, c: &Cell, r: &mut Report) -> bool {
    let before = r.findings.len();
    let fixed = fixed_angles(g);
    let differs = |x: f64, y: f64| (x - y).abs() > 1e-9_f64 * x.abs().max(y.abs()).max(1.);
    let mut flag = |code: usize, fields: &[usize], expected: &str| {
        let tags = fields
            .iter()
            .map(|&i| format!("_{}", CELL_TAGS[i]))
            .collect::<Vec<_>>();
        let observed = fields.iter().map(|&i| c.p[i]).collect::<Vec<_>>();
        let values = fields
            .iter()
            .map(|&i| format!("{} = {}", CELL_TAGS[i].rsplit('_').next().unwrap(), c.p[i]))
            .collect::<Vec<_>>()
            .join(", ");
        r.plat_id(
            code,
            'A',
            "SYM.METRIC",
            format!("{} requires {expected}. Found {values}", g.hm),
        );
        r.evidence(json!({"field":tags[0],"fields":tags,"values":observed,
            "space_group":g.hm,"constraint":expected,"cell":c.p}));
    };
    let equal = |i: usize, j: usize| !differs(c.p[i], c.p[j]);
    let wrong = |i: usize| fixed[i].is_some_and(|v| differs(c.p[i + 3], v));
    let all_right = !(0..3).any(wrong);
    match g.system.as_str() {
        "cubic" => {
            if !equal(0, 1) || !equal(1, 2) {
                flag(130, &[0, 1, 2], "a = b = c")
            }
            if !all_right {
                flag(131, &[3, 4, 5], "alpha = beta = gamma = 90 deg")
            }
        }
        "trigonal" if g.hm.ends_with(":R") => {
            if !equal(0, 1) || !equal(1, 2) {
                flag(139, &[0, 1, 2], "a = b = c")
            }
            if !equal(3, 4) || !equal(4, 5) {
                flag(140, &[3, 4, 5], "alpha = beta = gamma")
            }
        }
        "trigonal" | "hexagonal" => {
            if !equal(0, 1) {
                flag(132, &[0, 1], "a = b")
            }
            if wrong(0) || wrong(1) {
                flag(133, &[3, 4], "alpha = beta = 90 deg")
            }
            if wrong(2) {
                flag(134, &[5], "gamma = 120 deg")
            }
        }
        "tetragonal" => {
            if !equal(0, 1) {
                flag(135, &[0, 1], "a = b")
            }
            if !all_right {
                flag(136, &[3, 4, 5], "alpha = beta = gamma = 90 deg")
            }
        }
        "orthorhombic" if !all_right => flag(137, &[3, 4, 5], "alpha = beta = gamma = 90 deg"),
        "monoclinic" if fixed.iter().flatten().count() == 2 => {
            if c.p[3..].iter().filter(|&&v| differs(v, 90.)).count() > 1 {
                flag(138, &[3, 4, 5], "two cell angles fixed at 90 deg")
            } else if fixed[2].is_none() && wrong(1) {
                flag(159, &[4], "beta = 90 deg for unique axis c")
            }
        }
        _ => {}
    }
    r.findings.len() > before
}

pub(super) fn precision(g: &SpaceGroup, m: &Model, es: &[f64; 6], r: &mut Report) {
    let fixed = fixed_angles(g);
    let ids: Vec<_> = (0..3)
        .filter(|&i| fixed[i].is_some() && es[i + 3] > 0.)
        .collect();
    if !ids.is_empty() {
        let tags: Vec<_> = ids
            .iter()
            .map(|&i| format!("_{}", CELL_TAGS[i + 3]))
            .collect();
        let errors: Vec<_> = ids.iter().map(|&i| es[i + 3]).collect();
        r.plat(
            147,
            'C',
            format!(
                "Symmetry fixes angles with reported standard uncertainties in {}: {}",
                g.hm,
                tags.join(", ")
            ),
        );
        r.evidence(json!({"field":tags[0],"fields":tags,"su_deg":errors,"space_group":g.hm,"fixed_angles_deg":fixed}));
    }
    if g.system == "monoclinic"
        && fixed.iter().flatten().count() == 2
        && !es[3..].iter().any(|&u| u > 0.)
    {
        let free = fixed.iter().position(Option::is_none).unwrap() + 3;
        r.plat(
            182,
            'B',
            format!(
                "No standard uncertainty on the independent monoclinic angle _{}",
                CELL_TAGS[free]
            ),
        );
        r.evidence(
            json!({"field":format!("_{}",CELL_TAGS[free]),"space_group":g.hm,
            "angle_deg":m.c.p[free],"fixed_angles_deg":fixed}),
        );
    }
    if g.system == "triclinic" && g.centering == "P" {
        let [a, b, c, ..] = m.c.p;
        if a > b + 1e-6 || b > c + 1e-6 {
            r.plat(
                156,
                'G',
                "Triclinic axes are outside the conventional order a <= b <= c",
            );
            r.evidence(json!({"field":"_cell_length_a","lengths_A":[a,b,c]}));
        }
        // A change of signs alone does not indicate a shorter lattice vector.
        if let Ok((basis, p, _)) = crate::reduction::niggli(m.c.a)
            && let Ok(reduced) = Cell::from_basis(basis)
        {
            let mut lengths = [a, b, c];
            lengths.sort_by(f64::total_cmp);
            if (0..3).any(|i| reduced.p[i] < lengths[i] - 1e-6 * lengths[i]) {
                r.plat(
                    155,
                    'G',
                    "Shorter translations occur in the Niggli-reduced primitive cell",
                );
                r.evidence(
                    json!({"field":"_cell_length_a","cell":m.c.p,"niggli_cell":reduced.p,
                    "direct_basis_right_matrix":rows(p),"hkl_left_matrix":rows(p.transpose())}),
                );
            }
        }
    }
}
