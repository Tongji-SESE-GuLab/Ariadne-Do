//! Reference kernels for differential tests and reproducible timing. Only
//! built by "cargo test". The executable has no reference/fast mode switch.
use crate::{cif, files, lattice::*, model::Model, report::Report};
use serde_json::json;
use std::{
    collections::{BTreeMap, BTreeSet},
    hint::black_box,
    time::Instant,
};

impl Model {
    fn direct_contacts(&self, r: &mut Report) {
        if self.atoms.len() * self.images.len() > 85_000_000 || self.c.recip.max() > 5. {
            r.note("Periodic contact scan exceeds capacity");
            return;
        }
        for (i, x) in self.atoms.iter().enumerate() {
            if x.occ <= 0. {
                continue;
            }
            let p = self.images[self.origin[i]].p;
            let mut shared = BTreeSet::from([i]);
            let mut closest = BTreeMap::<usize, (f64, usize, H)>::new();
            for (j, im) in self.images.iter().enumerate() {
                let y = &self.atoms[im.site];
                if y.occ <= 0. {
                    continue;
                }
                let cutoff = 0.45_f64.max(0.72 * (x.e().cov + y.e().cov));
                self.c.shifts(im.p - p, cutoff, |s, _, d| {
                    if d < 0.002 {
                        shared.insert(im.site);
                        return;
                    }
                    if im.site < i || x.exclusive(y) || d >= cutoff {
                        return;
                    }
                    if closest.get(&im.site).is_none_or(|v| v.0 > d) {
                        closest.insert(im.site, (d, j, s));
                    }
                })
            }
            if shared.len() > 1 && shared.first() == Some(&i) {
                let total: f64 = shared.iter().map(|&j| self.atoms[j].occ).sum();
                let names = shared
                    .iter()
                    .map(|&j| self.atoms[j].label.as_str())
                    .collect::<Vec<_>>()
                    .join(", ");
                let (l, k) = if total > 1.005 {
                    ('A', "OCC.OVERLAP")
                } else {
                    ('G', "OCC.SHARED")
                };
                r.add(
                    l,
                    k,
                    format!("{names} share a position, occupancy sum {total:.4}"),
                )
            }
            for (_, (d, j, s)) in closest {
                let y = self.atom(j);
                let level = if x.occ < 0.999 || y.occ < 0.999 {
                    'C'
                } else if d < 0.5 {
                    'A'
                } else {
                    'B'
                };
                r.add(
                    level,
                    "GEO.SHORT",
                    format!("{} -- {} = {d:.4} A", x.label, y.label),
                );
                r.evidence(json!({"distance_A":d,"a":self.trace(self.origin[i],[0;3]),"b":self.trace(j,s)}))
            }
        }
        r.info("contacts", "completed")
    }
}
fn contacts(m: &Model, direct: bool) -> Report {
    let mut report = Report::default();
    if direct {
        m.direct_contacts(&mut report)
    } else {
        m.short_contacts(&mut report)
    }
    assert!(report.info.contains_key("contacts"));
    report
}
fn parse(s: &str) -> Model {
    let b = cif::parse(s).unwrap().remove(0);
    Model::make(&b, &mut Report::default()).unwrap()
}

#[test]
fn direct_and_indexed() {
    let mut seed = 0x1000461u64;
    let mut random = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((seed >> 32) as u32) as f64 / (u32::MAX as f64)
    };
    for &(a, b, c, ang, sg) in &[
        (0.91, 8., 33., 83., "P 1"),
        (4., 6., 19., 22., "P -1"),
        (7., 9., 13., 158., "P -1"),
        (8., 7., 18., 90., "P 21 21 21"),
        (42., 42., 42., 90., "F m -3 m"),
        (46., 100., 220., 96., "P -1"),
        (9., 14., 12., 90., "P 1"),
    ] {
        let mut cif = format!(
            "data_a\n_cell_length_a {a}\n_cell_length_b {b}\n_cell_length_c {c}\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma {ang}\n_space_group_name_H-M_alt '{sg}'\nloop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n_atom_site_disorder_group\n_atom_site_disorder_assembly\nC0 C 0 0 0 1 . .\nN0 N 0 1 0 0.45 1 A\nO0 O 0 0 0 0.55 2 A\nH0 H 0 0 0 0 . .\nS0 S 0.0001 0.01 0.99 1 . .\n"
        );
        for i in 1..=if sg.starts_with('F') { 24 } else { 88 } {
            let el = ["C", "N", "O", "Cl", "Zn", "H", "Ag"][i % 7];
            cif.push_str(&format!(
                "{el}{i} {el} {} {} {} 1 . .\n",
                random() * 4. - 2.,
                random(),
                random()
            ));
        }
        let m = parse(&cif);
        let a = contacts(&m, true);
        let b = contacts(&m, false);
        assert_eq!(json!(a), json!(b), "{sg} {ang}");
    }
}

/// Set ARIADNE_BENCH_INPUTS to the directory written by benchmark_performance.py.
#[test]
#[ignore = "paired contact microbenchmark, requires publication data"]
fn time_contacts() {
    let root = std::path::PathBuf::from(std::env::var_os("ARIADNE_BENCH_INPUTS").unwrap());
    for name in ["PMC13239017-P1.cif", "PMC4011292-P1.cif", "disorder-P1.cif"] {
        let m = parse(&files::read(root.join(name).to_str().unwrap()).unwrap());
        assert!(m.atoms.len() >= 8000);
        let mut times = [Vec::new(), Vec::new()];
        let reference = json!(contacts(&m, true));
        assert_eq!(reference, json!(contacts(&m, false)));
        for j in 0..5 {
            for k in [j % 2, 1 - j % 2] {
                let runs = if k == 0 { 1 } else { 25 };
                let start = Instant::now();
                let mut result = Report::default();
                for _ in 0..runs {
                    result = black_box(contacts(black_box(&m), k == 0));
                }
                times[k].push(start.elapsed().as_secs_f64() * 1000. / runs as f64);
                assert_eq!(reference, json!(result));
            }
        }
        let median = times.each_ref().map(|t| {
            let mut a = t.clone();
            a.sort_by(f64::total_cmp);
            a[2]
        });
        println!(
            "BENCH {}",
            json!({"kernel":"short_contacts","file":name,"sites":m.atoms.len(),"findings":reference["findings"].as_array().unwrap().len(),"before_ms":times[0],"after_ms":times[1],"median_ms":median,"speedup":median[0]/median[1],"match":true})
        );
    }
}
