use super::*;
use crate::reflection::Data;

const STRUCTURE: &str = "data_deriv
_cell_length_a 10.2
_cell_length_b 11.8
_cell_length_c 12.7
_cell_angle_alpha 90
_cell_angle_beta 103.1
_cell_angle_gamma 90
_space_group_name_H-M_alt 'P 1 21 1'
_diffrn_radiation_wavelength 0.71073
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
_atom_site_U_iso_or_equiv
_ariadne_atom_site_f_prime
_ariadne_atom_site_f_double_prime
_ariadne_atom_site_refine_xyz
_ariadne_atom_site_refine_u
_ariadne_atom_site_refine_occupancy
Ni1 Ni 0.2213 0.3314 0.27551 1 0.037 -3.0029 0.5091 1 1 0
C2 C 0.4829 0.1044 0.3282 0.56 0.045 0.009 0.002 1 1 1
H3 H 0.67001 -0.2452 1.1111 1 0.066 0 0 0 0 0
loop_
_atom_site_aniso_label
_atom_site_aniso_U_11
_atom_site_aniso_U_22
_atom_site_aniso_U_33
_atom_site_aniso_U_12
_atom_site_aniso_U_13
_atom_site_aniso_U_23
Ni1 0.046 0.042 0.049 -0.003 0.005 0.001
";

fn experiment(text: &str) -> Plan {
    experiment_with(text, json!({}))
}
fn experiment_with(text: &str, controls: Value) -> Plan {
    let block = cif::parse(text).unwrap().remove(0);
    let model = Model::make(&block, &mut Report::default()).unwrap();
    let mut hkl = String::new();
    for i in 1..=37 {
        let h = i % 7 - 3;
        let k = i % 9 + 1;
        let l = i % 11 - 5;
        if i % 2 == 0 {
            hkl.push_str(&format!("{} {} {} 10 1 -2\n", -h, k, -l));
        }
        if i % 3 == 0 {
            hkl.push_str(&format!("{} {} {} 10 1 -3\n", h, -k, l + 1));
        }
        if i % 6 == 0 {
            hkl.push_str(&format!("{} {} {} 10 1 -2\n", h, -k, l));
        }
        hkl.push_str(&format!(
            "{h} {k} {l} {} {} {}\n",
            i * 47 - 49,
            2 + i % 5,
            1 + i % 3
        ));
    }
    let data = Data::hkl(&hkl, "test", Some(5)).unwrap();
    let mut req = json!({"phase_relation":"same_phase_supported","domain_fractions":[0.51,0.33,0.16],"refine_domain_fractions":true});
    req.as_object_mut()
        .unwrap()
        .extend(controls.as_object().unwrap().clone());
    Plan::create(&block, &model, &data.rows, &req).unwrap()
}
fn near(x: f64, y: f64, rtol: f64, atol: f64) {
    assert!(
        (x - y).abs() <= atol + rtol * x.abs().max(y.abs()),
        "mismatch {x} vs {y}"
    );
}
fn residual(plan: &Plan, x: &[f64]) -> Vec<f64> {
    let st = plan.state(x);
    let mut f = cpu::factors(plan, &st.sites);
    for (amp, term) in f.iter_mut().zip(&plan.mask.table) {
        for (v, &c) in amp.iter_mut().zip(&term.z) {
            *v += c * st.solvent[0] * (term.argument * st.solvent[1]).exp();
        }
    }
    plan.groups
        .iter()
        .map(|g| {
            let power = plan
                .components(g)
                .iter()
                .map(|c| {
                    let [a, b] = f[c.id as usize];
                    st.fractions[c.domain as usize] * (a * a + b * b)
                })
                .sum::<f64>();
            let power = match plan.correction.mode {
                1 => power / (1. + st.response[0] * power * g.argument).sqrt(),
                2 => power * (1. - st.response[0] * (st.response[1] * g.argument).exp()).powi(2),
                _ => power,
            };
            g.weight * (st.scale * power - g.observed)
        })
        .collect()
}
#[test]
fn trilinear_overlap_all_derivatives() {
    for text in [
        STRUCTURE.to_owned(),
        STRUCTURE.replace("0.066 0 0 0 0 0", "0.066 0 0 1 0 0"),
    ] {
        let plan = experiment(&text);
        let mut x = plan.params.start.clone();
        // Nonzero shifts detect incorrect evaluation at the original positions.
        x[0] += 0.003;
        x[3] -= 0.001;
        let st = plan.state(&x);
        let mut backend = cpu::Cpu::new(&plan);
        let full = backend.evaluate(&plan, &st, Mode::Final).unwrap();
        let adj = backend.evaluate(&plan, &st, Mode::Gradient).unwrap();
        near(full.f, adj.f, 1e-12, 1e-12);
        let jac = backend.jacobian(&plan, &st);
        for j in 0..plan.p() {
            near(full.gradient[j], adj.gradient[j], 1e-10, 1e-7);
            let step = 1e-6;
            let mut hi = x.clone();
            hi[j] += step;
            let mut lo = x.clone();
            lo[j] -= step;
            for (i, (a, b)) in residual(&plan, &hi)
                .iter()
                .zip(residual(&plan, &lo))
                .enumerate()
            {
                near(jac[i * plan.p() + j], (a - b) / (2. * step), 2e-7, 2e-6);
            }
        }
        assert!(plan.n() < plan.components.len());
    }
}
#[test]
fn indistinguishable_domains_expose_null_space() {
    let b = cif::parse(STRUCTURE).unwrap().remove(0);
    let m = Model::make(&b, &mut Report::default()).unwrap();
    let obs = Data::hkl(
        "1 2 3 10 1 -1\n-1 2 -3 10 1 2\n2 6 4 -1 2 -1\n-2 6 -4 -1 2 2\n",
        "test",
        Some(5),
    )
    .unwrap();
    let p = Plan::create(
        &b,
        &m,
        &obs.rows,
        &json!({"phase_relation":"same_phase_supported","refine_domain_fractions":true}),
    )
    .unwrap();
    let mut cpu = cpu::Cpu::new(&p);
    let st = p.state(&p.params.start);
    let jac = cpu.jacobian(&p, &st);
    let h = dense::gram(&jac, p.p(), p.groups.len());
    let spec = dense::spectrum(h, p.groups.len(), p.rcond, || Ok(jac)).unwrap();
    assert_eq!(spec.method, "direct_qr_svd");
    assert_eq!(spec.rank, 2);
    assert_eq!(spec.nullspace.len(), p.p() - 2);
    near(
        spec.nullspace
            .iter()
            .map(|v| v[p.domain_col as usize].powi(2))
            .sum(),
        1.,
        0.,
        1e-11,
    );
}
#[test]
fn weak_singular_values_use_direct_jacobian() {
    let obs = vec![1., 1., 0., 0., 1e-8, 0., 0., 0., 1e-12];
    let gram = dense::gram(&obs, 3, 3);
    let spec = dense::spectrum(gram, 3, 1e-9, || Ok(obs)).unwrap();
    assert_eq!(spec.method, "direct_qr_svd");
    assert_eq!(spec.rank, 2);
    near(spec.s[1], 1e-8 / 2f64.sqrt(), 1e-7, 0.);
}
#[test]
fn friedel_not_collapsed() {
    let plan = experiment(STRUCTURE);
    let block = cif::parse(STRUCTURE).unwrap().remove(0);
    let model = Model::make(&block, &mut Report::default()).unwrap();
    let obs = Data::hkl(
        "1 2 3 10 1 1\n-1 -2 -3 10 1 1\n-1 2 -3 10 1 1\n",
        "test",
        Some(5),
    )
    .unwrap();
    let p = Plan::create(&block, &model, &obs.rows, &json!({})).unwrap();
    assert_eq!(p.n(), 2);
    assert_ne!(p.components[0].id, p.components[1].id);
    assert_eq!(p.components[0].id, p.components[2].id);
    let f = cpu::factors(&p, &p.state(&p.params.start).sites);
    assert!((dot(&f[0], &f[0]) - dot(&f[1], &f[1])).abs() > 0.01);
    assert_eq!(plan.nsym, 2);
}
#[cfg(feature = "cuda")]
#[test]
fn gpu_multidomain_and_cache_invalidation() {
    let plan = experiment(STRUCTURE);
    let mut backend = cuda::Gpu::new(&plan, false).unwrap();
    let mut cpu = cpu::Cpu::new(&plan);
    let st = plan.state(&plan.params.start);
    for mode in [Mode::Refresh, Mode::Gradient, Mode::Final] {
        let x = backend.evaluate(&plan, &st, mode).unwrap();
        let y = cpu.evaluate(&plan, &st, mode).unwrap();
        near(x.f, y.f, 1e-12, 1e-7);
        for (a, b) in x.gradient.iter().zip(&y.gradient) {
            near(*a, *b, 1e-10, 1e-7)
        }
        if mode == Mode::Refresh {
            let mut a = x.gradient;
            let mut b = y.gradient;
            backend.solve(&mut a).unwrap();
            cpu.solve(&mut b).unwrap();
            for (x, y) in a.iter().zip(&b) {
                near(*x, *y, 1e-7, 1e-8)
            }
        }
    }
    let a = backend.normal().unwrap();
    let b = cpu.normal().unwrap();
    for (x, y) in a.iter().zip(&b) {
        near(*x, *y, 1e-10, 1e-6)
    }
    let mut p = plan;
    p.max_eval = 1;
    for (i, changed) in ["", "", "groups", "", "groups", "sites", "fixed", ""]
        .into_iter()
        .enumerate()
    {
        match i {
            2 => p.groups[0].observed += 2.3,
            4 => {
                p.groups[1].weight = 0.;
                p.roles[1] = "audit"
            }
            5 => p.sites[p.active[0]].xyz[1] += 0.09,
            6 => p.fixed[0][0] += 1.4,
            7 => p.components[0].projection *= 0.75,
            _ => {}
        }
        let buffers = i > 0 && i != 7;
        let want_reuse = buffers && changed.is_empty();
        let mixed = i % 2 == 1;
        let gpu = cuda::fit(
            &p,
            if mixed { "cuda-mixed" } else { "cuda" },
            true,
            Instant::now(),
            Duration::from_secs(30),
        )
        .unwrap();
        let mut fresh = cpu::Cpu::new(&p);
        let expected = fresh
            .evaluate(&p, &p.state(&p.params.start), Mode::Final)
            .unwrap();
        near(gpu.objective, expected.f, 1e-11, 1e-7);
        let ops = &gpu.statistics["operators"];
        assert_eq!(ops["plan_reused"], want_reuse);
        assert_eq!(ops["buffers_reused"], buffers);
        assert_eq!(ops["precision_switched"], buffers);
        assert_eq!(
            ops["preconditioner_product"],
            if mixed { "FP32" } else { "FP64" }
        );
        if want_reuse {
            assert_eq!(ops["setup_h2d_bytes"], 0)
        }
        if !changed.is_empty() {
            let bytes = match changed {
                "groups" => 32 * p.groups.len(),
                "sites" => 128 * p.active.len(),
                _ => 16 * p.fixed.len(),
            };
            assert_eq!(ops["setup_h2d_bytes"], bytes);
            assert_eq!(ops["refreshed_tables"], json!([changed]));
        }
        assert_eq!(ops["jacobian_transfer_bytes"], 0);
        assert_eq!(ops["final_matrix_d2h_bytes"], 4 * p.p() * (p.p() + 1));
        assert_eq!(
            ops["stream_waits"].as_u64().unwrap(),
            ops["evaluations"].as_u64().unwrap() + u64::from(!buffers)
        );
    }
}

#[test]
fn filtered_starts_are_unique_and_physical() {
    let plan = experiment(STRUCTURE);
    let fractions = [
        "0.51,0.33,0.16".to_owned(),
        "0.25,0.50,0.25".to_owned(),
        "0.250,0.500,0.25".to_owned(),
    ];
    let (starts, _) = profile::starts(&plan, "multistart", &fractions).unwrap();
    for (i, s) in starts.iter().enumerate() {
        let st = plan.state(&s.x);
        assert!(st.fractions.iter().all(|&v| v > 0.));
        near(st.fractions.iter().sum(), 1., 0., 1e-12);
        assert!(
            starts[..i].iter().all(|old| old
                .x
                .iter()
                .zip(&s.x)
                .any(|(x, y)| (x - y).abs() > 1e-10))
        );
    }
    assert_eq!(
        starts
            .iter()
            .filter(|v| v.label == "custom_2" || v.label == "custom_3")
            .count(),
        1
    );
    assert!(profile::starts(&plan, "multistart", &["0,0.2,0.8".to_owned()]).is_err());
}

#[test]
fn cached_inverse_direction_matches_explicit_solve() {
    let p = experiment(STRUCTURE);
    let state = p.state(&p.params.start);
    let mut b = cpu::Cpu::new(&p);
    let g = b.evaluate(&p, &state, Mode::Refresh).unwrap().gradient;
    let mut inv = g.clone();
    b.solve(&mut inv).unwrap();
    let mut history = Vec::new();
    for k in 1..=4 {
        let step = (0..g.len())
            .map(|j| ((j * k + 4) as f64).cos())
            .collect::<Vec<_>>();
        let y = step
            .iter()
            .enumerate()
            .map(|(j, v)| v * (1. + (j % 5) as f64))
            .collect::<Vec<_>>();
        let mut inverse = y.clone();
        b.solve(&mut inverse).unwrap();
        history.push(Update {
            sy: dot(&step, &y),
            step,
            y,
            inverse_y: Some(inverse),
        });
    }
    let x = direction(&mut b, &g, None, &history).unwrap();
    let y = direction(&mut b, &g, Some(&inv), &history).unwrap();
    for (a, b) in x.into_iter().zip(y) {
        near(a, b, 5e-9, 1e-9)
    }
}

#[cfg(any(target_os = "macos", ariadne_mvec))]
#[test]
fn accelerated_terms_match_scalar_on_uneven_tiles() {
    let b = cif::parse(include_str!("../../examples/hklf5/model.cif"))
        .unwrap()
        .remove(0);
    let m = Model::make(&b, &mut Report::default()).unwrap();
    let data = Data::hkl(
        include_str!("../../examples/hklf5/overlap.hkl"),
        "test",
        Some(5),
    )
    .unwrap();
    let stop = data.rows.iter().position(|o| o.group > 371).unwrap();
    let plan = Plan::create(
        &b,
        &m,
        &data.rows[..stop],
        &json!({"phase_relation":"same_phase_supported"}),
    )
    .unwrap();
    let sites = plan.state(&plan.params.start).sites;
    assert!(sites.len() >= 8 && sites.len() * plan.nsym <= 1024 && plan.n() >= 64);
    let mut reference = vec![[0., 0.]; plan.n()];
    let mut terms = vec![[0., 0.]; plan.n() * sites.len() * plan.nsym];
    cpu::scalar_forward(&plan, &sites, &mut reference, &mut terms);
    let vector = cpu::factors(&plan, &sites);
    for (a, b) in vector.iter().flatten().zip(reference.iter().flatten()) {
        near(*a, *b, 1e-12, 5e-12)
    }
    let mut direct = cpu::Cpu::new(&plan);
    let mut vecf = vec![[0., 0.]; plan.n()];
    let mut vect = vec![[0., 0.]; terms.len()];
    cpu::forward(&plan, &sites, &mut vecf, &mut vect);
    for (a, b) in vect.iter().flatten().zip(terms.iter().flatten()) {
        near(*a, *b, 1e-12, 5e-13)
    }
    let _ = direct
        .evaluate(&plan, &plan.state(&plan.params.start), Mode::Gradient)
        .unwrap();
}

#[cfg(feature = "cuda")]
#[test]
fn session_restores_sigma_after_empirical_weights() {
    let mut plan = experiment(STRUCTURE);
    plan.max_eval = 1;
    let state = plan.state(&plan.params.start);
    let mut cpu = cpu::Cpu::new(&plan);
    let sigma = cpu.evaluate(&plan, &state, Mode::Final).unwrap().f;
    let weight = weighting::Specification {
        a: 0.05,
        b: 2.5,
        cycles: 1,
        absolute: true,
    };
    cpu.freeze(weight.a, weight.measured_b(state.scale));
    let frozen = cpu.evaluate(&plan, &state, Mode::Final).unwrap().f;
    assert!(sigma > frozen);
    for (i, spec) in [Some(weight), None, Some(weight), None]
        .into_iter()
        .enumerate()
    {
        plan.weighting = spec;
        let v = cuda::fit(&plan, "cuda", true, Instant::now(), Duration::from_secs(60)).unwrap();
        near(
            v.objective,
            if spec.is_some() { frozen } else { sigma },
            1e-10,
            1e-8,
        );
        assert_eq!(v.statistics["operators"]["plan_reused"], i > 0);
    }
}

fn on_site(group: &str, position: &str) -> Plan {
    let mut text = STRUCTURE
        .replace("P 1 21 1", group)
        .replace("0.2213 0.3314 0.27551", position);
    if ["P 4", "P 4 m m", "P 3", "P 3 2 1", "P m -3 m", "R 3:R"].contains(&group) {
        text = text.replace("11.8", "10.2").replace("103.1", "90");
        if group.starts_with("P 3") {
            text = text.replace("_cell_angle_gamma 90", "_cell_angle_gamma 120");
        }
        if matches!(group, "P m -3 m" | "R 3:R") {
            text = text.replace("12.7", "10.2");
        }
        if group == "R 3:R" {
            text = text
                .replace(" 90\n", " 79\n")
                .replace("0.066 0 0 0 0 0", "0.066 0 0 1 0 0");
        }
    }
    experiment(&text)
}

#[test]
fn site_stabilizer_orbits_gradients_and_adps() {
    for (group, xyz, order, positions, tensors) in [
        ("P -1", "0 0 0", 2, 0, 6),
        ("P 1 2 1", "0 0.123 0.5", 2, 1, 4),
        ("P 1 m 1", "0.212 0.5000001 0.132", 2, 2, 4),
        ("P 4", "0 0 0.52", 4, 1, 2),
        ("P 4 m m", "0.132 0.132 0.62", 2, 2, 4),
        ("P 3", "0.333333 0.666667 0.764", 3, 1, 2),
        ("P m -3 m", "0 0 0", 48, 0, 1),
        ("R 3:R", "0.21 0.21 0.21", 3, 0, 2),
    ] {
        let plan = on_site(group, xyz);
        let q = plan.projections[0].as_ref().unwrap();
        assert_eq!(
            (q.order, q.pos.len(), q.adps.len()),
            (order, positions, tensors),
            "{group}"
        );
        let mut x = plan.params.start.clone();
        for (j, v) in x.iter_mut().enumerate() {
            *v += 0.0007 * (j as f64 * 0.3).cos()
        }
        let state = plan.state(&x);
        let mut backend = cpu::Cpu::new(&plan);
        let jac = backend.jacobian(&plan, &state);
        let gradient = backend
            .evaluate(&plan, &state, Mode::Gradient)
            .unwrap()
            .gradient;
        let full = backend
            .evaluate(&plan, &state, Mode::Final)
            .unwrap()
            .gradient;
        for j in 0..plan.p() {
            near(full[j], gradient[j], 1e-8, 2e-7);
            let step = 2e-7;
            let mut hi = x.clone();
            hi[j] += step;
            let mut lo = x.clone();
            lo[j] -= step;
            for (i, (a, b)) in residual(&plan, &hi)
                .iter()
                .zip(residual(&plan, &lo))
                .enumerate()
            {
                near(jac[i * plan.p() + j], (a - b) / (2. * step), 1e-6, 2e-5);
            }
        }
        let mut invalid = x.clone();
        invalid[plan.sites[0].adp as usize] = -1.;
        assert!(plan.try_state(&invalid).is_none());
    }
}
#[cfg(feature = "cuda")]
#[test]
fn gpu_special_positions_projected_state_and_exclusions() {
    for (group, xyz) in [
        ("C 1 2/c 1", "0 0 0"),
        ("P m -3 m", "0 0 0"),
        ("P 4 m m", "0.14 0.14 0.61"),
        ("P 3", "0.333333 0.666667 0.411"),
    ] {
        let mut p = on_site(group, xyz);
        p.groups[3].weight = 0.;
        p.roles[3] = "audit";
        p.groups[8].weight = 0.;
        p.roles[8] = "excluded";
        let mut gpu = cuda::Gpu::new(&p, false).unwrap();
        let mut cpu = cpu::Cpu::new(&p);
        let mut x = p.params.start.clone();
        cpu.freeze(0.04, 0.52);
        gpu.freeze(0.04, 0.52);
        for mode in [Mode::Refresh, Mode::Gradient, Mode::Final] {
            for v in &mut x {
                *v += 0.00051
            }
            let st = p.state(&x);
            let a = cpu.evaluate(&p, &st, mode).unwrap();
            let b = gpu.evaluate(&p, &st, mode).unwrap();
            near(a.f, b.f, 1e-10, 1e-7);
            for (&i, &j) in a.gradient.iter().zip(&b.gradient) {
                near(i, j, 1e-9, 1e-6)
            }
        }
        let a = cpu.normal().unwrap();
        let b = gpu.normal().unwrap();
        for (&i, &j) in a.iter().zip(&b) {
            near(i, j, 1e-9, 1e-5)
        }
    }
}

fn constrained_with(same: bool) -> Plan {
    let model=STRUCTURE.replace("H3 H","C4 C 1.4829 0.1044 0.3282 0.44 0.045 0.009 0.002 1 1 1\nN5 N 0.4148 0.3726 0.5709 0.44 0.032 0.003 0.02 1 1 1\nO6 O 0.703 0.7032 0.1035 0.44 0.032 0.003 0.02 1 1 1\nH3 H");
    let controls = json!({"constraints":[
        {"type":"equal_xyz","atoms":["C2","C4"]},{"type":"equal_adp","atoms":["C2","C4"]},
        {"type":"occupancy_sum","atoms":["C2","C4"]},{"type":"equal_occupancy","atoms":["N5","O6"]},
        {"type":"riding","atoms":["Ni1","H3"],"factor":1.2}],
        "restraints":[
        {"type":"distance","atoms":["C2","H3"],"target":1.1,"sigma":0.02},
        {"type":"angle","atoms":["C2","Ni1","N5"],"target":115.,"sigma":2.5},
        {"type":"similar_distance","pairs":[["Ni1","N5"],["N5","C2"],["Ni1","O6"]],"sigma":0.03},
        {"type":"planarity","atoms":["C2","Ni1","O6","N5","H3"],"sigma":0.05},
        {"type":"adp_similarity","atoms":["C4",{"label":"Ni1","symop":"-x,y+1/2,-z"}],"sigma":0.01},
        {"type":"enhanced_rigid_bond","atoms":["Ni1","C2"],"sigma":0.01},
        {"type":"chiral_volume","atoms":["C2","Ni1","O6","N5"],"target":7.5,"sigma":1.1},
        {"type":"adp_isotropy","atoms":["Ni1"],"sigma":0.02},
        {"type":"rigid_bond","atoms":[{"label":"Ni1","symop":"-x,y+1/2,-z","translation":[1,0,0]},"H3"],"sigma":0.004}
    ]});
    let model = if same {
        model
    } else {
        model.replace("C4 C 1.4829", "C4 O 1.4829")
    };
    experiment_with(&model, controls)
}
#[test]
fn chemical_chain_rule() {
    let plan = constrained_with(false);
    let mut x = plan.params.start.clone();
    for (k, v) in x.iter_mut().enumerate() {
        *v += 0.0007 * (k as f64).sin()
    }
    let st = plan.state(&x);
    let sites = links::physical(&plan, &st);
    near(sites[1].0.occ + sites[2].0.occ, 1., 0., 1e-14);
    near(
        sites[5].0.l[0].powi(2),
        sites[0].0.tensor().trace() * 0.4,
        0.,
        1e-14,
    );
    let mut cpu = cpu::Cpu::new(&plan);
    let mut jac = cpu.jacobian(&plan, &st);
    let extra = plan.restraints.evaluate(&plan, &st).unwrap();
    extra.append(&mut jac, plan.p());
    let eval = |x: &[f64]| {
        let mut r = residual(&plan, x);
        r.extend(
            plan.restraints
                .evaluate(&plan, &plan.state(x))
                .unwrap()
                .rows
                .iter()
                .map(|v| v.0),
        );
        r
    };
    let r = eval(&x);
    let full = cpu.evaluate(&plan, &st, Mode::Refresh).unwrap();
    let adj = cpu.evaluate(&plan, &st, Mode::Gradient).unwrap();
    near(dot(&r, &r), adj.f, 1e-12, 1e-9);
    for j in 0..x.len() {
        let step = 1e-6;
        let mut xp = x.clone();
        xp[j] += step;
        let mut xm = x.clone();
        xm[j] -= step;
        let (a, b) = (eval(&xp), eval(&xm));
        let mut g = 0.;
        for i in 0..r.len() {
            let exact = jac[i * x.len() + j];
            let num = (a[i] - b[i]) / (2. * step);
            if (num - exact).abs() > 2e-5 + exact.abs() * 1e-6 {
                panic!(
                    "{} row {i}: analytical {exact}, numerical {num}",
                    plan.params.names[j]
                )
            }
            g += exact * r[i];
        }
        near(full.gradient[j], g, 2e-10, 1e-5);
        near(adj.gradient[j], g, 2e-10, 1e-5);
    }
}

#[cfg(feature = "cuda")]
#[test]
fn gpu_chemical_projection_and_pinned_reuse() {
    let plan = constrained_with(false);
    for mixed in [false, true] {
        let mut gpu = cuda::Gpu::new(&plan, mixed).unwrap();
        let mut cpu = cpu::Cpu::new(&plan);
        cpu.set_mixed(mixed);
        for t in 0..3 {
            let mut x = plan.params.start.clone();
            for (i, v) in x.iter_mut().enumerate() {
                *v += 0.001 * ((i + 3 * t) as f64).cos()
            }
            let state = plan.state(&x);
            for mode in [Mode::Refresh, Mode::Gradient, Mode::Final] {
                let a = cpu.evaluate(&plan, &state, mode).unwrap();
                let b = gpu.evaluate(&plan, &state, mode).unwrap();
                near(a.f, b.f, 1e-11, 1e-7);
                for (u, v) in a.gradient.iter().zip(&b.gradient) {
                    near(*u, *v, 1e-9, 1e-7)
                }
                if mode == Mode::Refresh && !mixed {
                    let mut u = a.gradient;
                    cpu.solve(&mut u).unwrap();
                    let z = b.inverse_gradient.unwrap();
                    for (j, (&x, &y)) in u.iter().zip(&z).enumerate() {
                        if (x - y).abs() > 1e-6 + 1e-5 * x.abs() {
                            panic!("refresh {t}, {}: CPU {x}, GPU {y}", plan.params.names[j]);
                        }
                    }
                }
                if mode == Mode::Final {
                    let u = cpu.normal().unwrap();
                    let v = gpu.normal().unwrap();
                    for (x, y) in u.iter().zip(v.iter()) {
                        near(*x, *y, 1e-10, 1e-6)
                    }
                    break;
                }
            }
        }
    }
}

#[test]
fn identical_disorder_components_unidentifiable() {
    let mut plan = constrained_with(true);
    plan.max_eval = 1;
    let mut cpu = cpu::Cpu::new(&plan);
    let fit = optimize(&plan, &mut cpu, Instant::now(), Duration::from_secs(10)).unwrap();
    let index = plan
        .params
        .names
        .iter()
        .position(|x| x == "occupancy_logit[C2,C4]")
        .unwrap();
    assert!(fit.spectrum.rank < plan.p());
    assert!(fit.spectrum.nullspace.iter().any(|v| v[index].abs() > 0.99));
    #[cfg(feature = "cuda")]
    {
        let gpu = cuda::fit(
            &plan,
            "cuda",
            false,
            Instant::now(),
            Duration::from_secs(10),
        )
        .unwrap();
        assert_eq!(gpu.spectrum.rank, fit.spectrum.rank);
        assert!(gpu.spectrum.nullspace.iter().any(|v| v[index].abs() > 0.99));
    }
}

#[test]
fn rotor_moving_axis_and_complementary_occupancy() {
    let model = STRUCTURE.replace(
        "H3 H 0.67001 -0.2452 1.1111 1 0.066 0 0 0 0 0",
        "O4 O 0.4212 0.0134 0.489 0.44 0.032 0 0 1 1 1\nH3 H 0.5401 0.091 0.3891 1 0.066 0 0 0 0 0",
    );
    let plan = experiment_with(
        &model,
        json!({"constraints":[
            {"type":"rotor","atoms":["C2","H3"],"axis":{"label":"O4","symop":"x,y,z"},"factor":1.5},
            {"type":"occupancy_variable","atoms":["C2","O4"],"factors":[1.,-1.],"fraction":0.56}
        ]}),
    );
    let mut x = plan.params.start.clone();
    let get = |name: &str| plan.params.names.iter().position(|v| v == name).unwrap();
    x[get("C2.torsion_rad")] = 1.34;
    x[get("C2.position_mode[2]")] = 0.006;
    x[get("O4.position_mode[1]")] = 0.012;
    x[get("C2.occupancy_variable")] = 0.427;
    let mut cpu = cpu::Cpu::new(&plan);
    let st = plan.state(&x);
    let sites = links::physical(&plan, &st);
    near(sites[1].0.occ, 0.427, 0., 1e-14);
    near(sites[2].0.occ, 0.573, 0., 1e-14);
    let jac = cpu.jacobian(&plan, &st);
    for j in 0..x.len() {
        let mut xp = x.clone();
        let mut xm = x.clone();
        xp[j] += 1e-6;
        xm[j] -= 1e-6;
        for (i, (a, b)) in residual(&plan, &xp)
            .iter()
            .zip(residual(&plan, &xm))
            .enumerate()
        {
            near(jac[i * plan.p() + j], (a - b) * 5e5, 1e-6, 2e-5);
        }
    }
}

#[test]
fn rigid_body_inclined_cell_and_lattice_wrap() {
    let model = STRUCTURE.replace(
        "H3 H 0.67001 -0.2452 1.1111 1 0.066 0 0 0 0 0",
        "H4 H 0.4212 0.0134 0.489 1 0.032 0 0 0 0 0\nH3 H 1.5401 0.091 0.3891 1 0.066 0 0 0 0 0",
    );
    let plan = experiment_with(
        &model,
        json!({"constraints":[
            {"type":"rigid_body","atoms":["C2","H3","H4"]},
            {"type":"uiso_ratio","atoms":["C2","H3","H4"],"factor":1.5}
        ]}),
    );
    let mut cpu = cpu::Cpu::new(&plan);
    for a in [[0.; 3], [0.32, -0.71, 0.05], [1e-5, 2e-6, -3e-6]] {
        let mut x = plan.params.start.clone();
        let offset = plan
            .params
            .names
            .iter()
            .position(|v| v == "C2.rotation_x_rad")
            .unwrap();
        x[offset..offset + 3].copy_from_slice(&a);
        let st = plan.state(&x);
        let jac = cpu.jacobian(&plan, &st);
        for j in 0..x.len() {
            let mut xp = x.clone();
            let mut xm = x.clone();
            xp[j] += 1e-6;
            xm[j] -= 1e-6;
            for (i, (a, b)) in residual(&plan, &xp)
                .iter()
                .zip(residual(&plan, &xm))
                .enumerate()
            {
                near(jac[i * plan.p() + j], (a - b) * 5e5, 1e-6, 2e-5);
            }
        }
    }
}

#[test]
fn extinction_and_babinet_follow_the_complete_signed_group() {
    for opts in [
        json!({"extinction":0.0023}),
        json!({"swat":[0.26,0.27]}),
        json!({"extinction":0.004,"refine_correction":false}),
    ] {
        let plan = experiment_with(STRUCTURE, json!({"options":opts}));
        let mut cpu = cpu::Cpu::new(&plan);
        let mut x = plan.params.start.clone();
        x[0] += 0.003;
        let st = plan.state(&x);
        let jac = cpu.jacobian(&plan, &st);
        let grad = cpu.evaluate(&plan, &st, Mode::Gradient).unwrap().gradient;
        let r = residual(&plan, &x);
        for j in 0..x.len() {
            let eps = if plan.params.names[j] == "extinction" {
                2e-8
            } else {
                1e-6
            };
            let mut xp = x.clone();
            let mut xm = x.clone();
            xp[j] += eps;
            xm[j] -= eps;
            for (i, (a, b)) in residual(&plan, &xp)
                .iter()
                .zip(residual(&plan, &xm))
                .enumerate()
            {
                near(jac[i * plan.p() + j], (a - b) / (2. * eps), 2e-6, 2e-5);
            }
            near(
                grad[j],
                r.iter()
                    .enumerate()
                    .map(|(i, &v)| v * jac[i * plan.p() + j])
                    .sum(),
                1e-8,
                1e-6,
            );
        }
    }
}

#[cfg(feature = "cuda")]
#[test]
fn gpu_empirical_laws_and_rigid_response() {
    let model = STRUCTURE.replace(
        "H3 H 0.67001 -0.2452 1.1111 1 0.066 0 0 0 0 0",
        "H4 H 0.4212 0.0134 0.489 1 0.032 0 0 0 0 0\nH3 H 1.5401 0.091 0.3891 1 0.066 0 0 0 0 0",
    );
    for options in [
        json!({"extinction":0.005}),
        json!({"swat":[0.3,0.2]}),
        json!({"extinction":0.024,"refine_correction":false}),
    ] {
        let p = experiment_with(
            &model,
            json!({"options":options,"constraints":[{"type":"rigid_body","atoms":["C2","H3","H4"]}]}),
        );
        let mut x = p.params.start.clone();
        let rot = p
            .params
            .names
            .iter()
            .position(|v| v == "C2.rotation_y_rad")
            .unwrap();
        x[rot] = 0.7;
        let state = p.state(&x);
        for mixed in [false, true] {
            let mut gpu = cuda::Gpu::new(&p, mixed).unwrap();
            let mut cpu = cpu::Cpu::new(&p);
            cpu.freeze(0.05, 1.2);
            gpu.freeze(0.05, 1.2);
            for mode in [Mode::Refresh, Mode::Gradient, Mode::Final] {
                let a = cpu.evaluate(&p, &state, mode).unwrap();
                let b = gpu.evaluate(&p, &state, mode).unwrap();
                near(a.f, b.f, 1e-11, 1e-8);
                for (i, j) in a.gradient.iter().zip(&b.gradient) {
                    near(*i, *j, 1e-9, 1e-8)
                }
            }
            let a = cpu.normal().unwrap();
            let b = gpu.normal().unwrap();
            for (i, j) in a.iter().zip(b.iter()) {
                near(*i, *j, 1e-10, 1e-6)
            }
        }
    }
}

#[test]
fn partial_factor_derivatives_project_before_summing_twin_domains() {
    let mut text = String::from(STRUCTURE);
    text.push_str(
        "_shelx_res_file\n;\nABIN 2 3\nFVAR 0.1 0.79 0.11\nHKLF 5\n;\n_shelx_fab_file\n;\n",
    );
    for i in 1..=37 {
        let h = i % 7 - 3;
        let k = i % 9 + 1;
        let l = i % 11 - 5;
        text.push_str(&format!(
            "{h} {k} {l} 2.5 -0.27\n{} {} {} 1.66 0.371\n",
            -h,
            k,
            -l - 1
        ));
    }
    text.push_str("0 0 0\ntrailer\n;\n");
    let p = experiment_with(
        &text,
        json!({"options":{"extinction":0.002},"constraints":[{"type":"riding","atoms":["C2","H3"],"factor":1.2}]}),
    );
    assert_eq!(p.mask.n, 2);
    assert_eq!(p.mask.evidence["missing_work"], 0);
    let mut x = p.params.start.clone();
    x[p.mask.col as usize] = 0.654;
    x[p.mask.col as usize + 1] = 0.055;
    let st = p.state(&x);
    let mut cpu = cpu::Cpu::new(&p);
    let jac = cpu.jacobian(&p, &st);
    let grad = cpu.evaluate(&p, &st, Mode::Gradient).unwrap().gradient;
    let r = residual(&p, &x);
    for j in 0..x.len() {
        let eps = if p.params.names[j] == "extinction" {
            2e-8
        } else {
            1e-6
        };
        let mut xp = x.clone();
        let mut xm = x.clone();
        xp[j] += eps;
        xm[j] -= eps;
        for (i, (a, b)) in residual(&p, &xp).iter().zip(residual(&p, &xm)).enumerate() {
            near(jac[i * p.p() + j], (a - b) / (2. * eps), 2e-6, 2e-5);
        }
        near(
            grad[j],
            r.iter()
                .enumerate()
                .map(|(i, &v)| v * jac[i * p.p() + j])
                .sum(),
            1e-8,
            1e-6,
        );
    }
    #[cfg(feature = "cuda")]
    {
        for mixed in [false, true] {
            let mut gpu = cuda::Gpu::new(&p, mixed).unwrap();
            for mode in [Mode::Refresh, Mode::Gradient, Mode::Final] {
                let a = cpu.evaluate(&p, &st, mode).unwrap();
                let b = gpu.evaluate(&p, &st, mode).unwrap();
                near(a.f, b.f, 1e-11, 1e-8);
                for (i, j) in a.gradient.iter().zip(&b.gradient) {
                    near(*i, *j, 1e-9, 1e-7)
                }
            }
            let a = cpu.normal().unwrap();
            let b = gpu.normal().unwrap();
            for (i, j) in a.iter().zip(b.iter()) {
                near(*i, *j, 1e-10, 1e-6)
            }
        }
    }
}

#[test]
fn variable_radii_rotor_on_metric_rigid_body() {
    use crate::lattice::{Cell, V};
    let model=STRUCTURE.replace("H3 H 0.67001 -0.2452 1.1111 1 0.066 0 0 0 0 0",
        "C4 C 0.4212 0.0134 0.389 1 0.032 0 0 1 1 0\nC5 C 0.5401 0.091 0.3891 1 0.066 0 0 1 1 0\nH3 H 1.5902 0.094 0.4601 1 0.066 0 0 0 0 0\nH4 H 0.5632 0.092 0.309 1 0.066 0 0 0 0 0");
    let plan = experiment_with(
        &model,
        json!({"constraints":[
            {"type":"rigid_body","atoms":["C2","C4","C5"],"refine_size":true},
            {"type":"rotor","axis":"C4","atoms":["C5","H3","H4"],"factor":1.5,"refine_distance":true}
        ]}),
    );
    let mut cpu = cpu::Cpu::new(&plan);
    let mut x = plan.params.start.clone();
    let get = |name: &str| plan.params.names.iter().position(|v| v == name).unwrap();
    x[get("C2.rotation_z_rad")] = 0.32;
    x[get("C2.rigid_scale")] = 0.936;
    x[get("C5.torsion_rad")] = 1.24;
    x[get("C5.bond_shift_A")] = 0.084;
    x[get("C2.position_mode[0]")] = 0.071;
    let st = plan.state(&x);
    let c = Cell::new([10.2, 11.8, 12.7, 90., 103.1, 90.]).unwrap();
    let distance = |s: &State, i: usize, j: usize| {
        let sites = links::physical(&plan, s);
        c.nearest(V::from(sites[i].0.xyz) - V::from(sites[j].0.xyz))
            .1
            .norm()
    };
    let input = plan.state(&plan.params.start);
    for i in [2, 3] {
        near(
            distance(&st, 1, i),
            0.936 * distance(&input, 1, i),
            0.,
            1e-12,
        );
    }
    for i in [4, 5] {
        near(
            distance(&st, 3, i),
            0.084 + distance(&input, 3, i),
            0.,
            1e-12,
        );
    }
    let jac = cpu.jacobian(&plan, &st);
    for j in 0..x.len() {
        let mut xp = x.clone();
        let mut xm = x.clone();
        xp[j] += 1e-6;
        xm[j] -= 1e-6;
        for (i, (a, b)) in residual(&plan, &xp)
            .iter()
            .zip(residual(&plan, &xm))
            .enumerate()
        {
            near(jac[i * plan.p() + j], (a - b) * 5e5, 1e-6, 2e-5);
        }
    }
}
