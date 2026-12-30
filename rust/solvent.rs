//! Periodic rolling-probe geometry and masked Fourier projections.
//! Volumes distinguish accessible probe centres, their swept volume and
//! the union of atomic van der Waals spheres. Each voxel is counted once.
use crate::{
    diffraction::{C, Calc, enumerate},
    files,
    fourier::Grid,
    graph::{insert_vector, sub},
    lattice::*,
    model::Model,
    options::Args,
    report::Report,
    rolling,
};
use anyhow::{Result, ensure};
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, BTreeSet, VecDeque},
    fmt::Write,
};

#[derive(Default)]
struct Cavity {
    centers: usize,
    volume: usize,
    centroid: V,
    basis: Vec<H>,
    area: f64,
    max_radius: f64,
    max_xyz: V,
    electrons: f64,
}
struct Space {
    grid: Grid,
    owner: Vec<u32>,
    pockets: Vec<rolling::Pocket>,
    cavities: Vec<Cavity>,
    occupied: usize,
    center_count: usize,
    voxel: f64,
    radii: BTreeMap<String, f64>,
}
pub fn mesh(m: &Model, step: f64, calc: Option<&Calc>) -> Result<Grid> {
    let mut n: [usize; 3] =
        std::array::from_fn(|j| 2 * ((m.c.p[j] / (step * 2.)).round() as usize).max(2));
    if let Some(calc) = calc {
        n = Grid::diffraction(m, calc, step)?.n
    }
    // Ensure that every symmetry operator acts exactly on the grid.
    // Equalise axes that mix under rotations, using the joint denominator
    // of every fractional translation acting in that connected subspace.
    for i in 0..3 {
        let mut axes = [false; 3];
        axes[i] = true;
        for _ in 0..3 {
            for op in &m.ops {
                for j in 0..3 {
                    for k in 0..3 {
                        if op.rot[(j, k)] != 0 && (axes[j] || axes[k]) {
                            axes[j] = true;
                            axes[k] = true
                        }
                    }
                }
            }
        }
        let mut count = (0..3).filter(|&j| axes[j]).map(|j| n[j]).max().unwrap();
        while (0..3).any(|j| axes[j] && m.ops.iter().any(|op| (count * op.t[j] as usize) % 24 != 0))
        {
            count += 1
        }
        for j in 0..3 {
            if axes[j] {
                n[j] = count
            }
        }
    }
    let len = n
        .iter()
        .try_fold(1usize, |x, &y| x.checked_mul(y))
        .unwrap_or(usize::MAX);
    ensure!(
        len <= 12_000_000,
        "symmetry-compatible grid exceeds 12 million samples. Increase --grid"
    );
    Ok(Grid { n, len })
}
impl Space {
    fn build(m: &Model, a: &Args, grid: Grid) -> Result<Self> {
        let mut radii = m
            .counts
            .keys()
            .map(|el| (el.clone(), (ELEMENTS[el].vdw * 100.).round() * 0.01))
            .collect::<BTreeMap<_, _>>();
        if let Some(f) = &a.radii {
            let custom: BTreeMap<String, f64> = serde_json::from_str(&files::read(f)?)?;
            for (k, v) in custom {
                ensure!(
                    ELEMENTS.contains_key(&k) && (0.1..=5.).contains(&v),
                    "invalid radius for {k}"
                );
                radii.insert(k, v);
            }
        }
        let surface = rolling::surface(m, grid, &radii, a.probe)?;
        let occupied = surface.iter().filter(|x| **x == rolling::ATOM).count();
        let allowed = |i: usize| surface[i] == rolling::FREE;
        let mut owner = vec![0u32; grid.len];
        let mut translations = vec![[0; 3]; grid.len];
        let mut cavities = Vec::new();
        let mut center_count = 0usize;
        let area =
            V::from_fn(|i, _| m.c.volume * m.c.recip[i] * grid.n[i] as f64 / grid.len as f64);
        for start in 0..grid.len {
            if !allowed(start) || owner[start] != 0 {
                continue;
            }
            ensure!(
                cavities.len() < 200_000,
                "excessive number of void components"
            );
            let id = (cavities.len() + 1) as u32;
            let mut cavity = Cavity::default();
            let mut queue = VecDeque::from([start]);
            owner[start] = id;
            while let Some(i) = queue.pop_front() {
                center_count += 1;
                cavity.centers += 1;
                let pos = grid.xyz(i);
                let current = translations[i];
                cavity.centroid +=
                    V::from_fn(|a, _| pos[a] as f64 / grid.n[a] as f64) + vec(current);
                let mut stride = 1;
                for axis in 0..3 {
                    let n = grid.n[axis];
                    // A single ± stride and a boundary branch replace six
                    // sets of 3D Euclidean divisions in the flood fill.
                    let prev = if pos[axis] == 0 {
                        (i + (n - 1) * stride, -1)
                    } else {
                        (i - stride, 0)
                    };
                    let next = if pos[axis] as usize + 1 == n {
                        (i - (n - 1) * stride, 1)
                    } else {
                        (i + stride, 0)
                    };
                    for (k, wrap) in [prev, next] {
                        if !allowed(k) {
                            cavity.area += area[axis];
                            continue;
                        }
                        if owner[k] != 0 && cavity.basis.len() == 3 {
                            continue;
                        }
                        let mut shift = current;
                        shift[axis] += wrap;
                        if owner[k] == 0 {
                            owner[k] = id;
                            translations[k] = shift;
                            queue.push_back(k)
                        } else if owner[k] == id && shift != translations[k] {
                            insert_vector(&mut cavity.basis, sub(shift, translations[k]))
                        }
                    }
                    stride *= n;
                }
            }
            cavity.centroid = wrap(cavity.centroid / cavity.centers as f64);
            cavity.volume = cavity.centers;
            cavities.push(cavity);
        }
        drop(translations);
        let count = cavities.len();
        if a.full || a.command == "void" || a.command == "squeeze" {
            for (c, best) in cavities
                .iter_mut()
                .zip(rolling::largest(m, grid, &radii, &owner, count, a.probe))
            {
                if let Some((radius, i)) = best {
                    c.max_radius = radius;
                    c.max_xyz = grid.frac(i)
                }
            }
        }
        let pockets = rolling::dilate(&m.c, grid, a.probe, &surface, &mut owner, count)?;
        for (i, &id) in owner.iter().enumerate() {
            if id > 0 && !allowed(i) {
                cavities[id as usize - 1].volume += 1
            }
        }
        Ok(Self {
            grid,
            owner,
            pockets,
            cavities,
            occupied,
            center_count,
            voxel: m.c.volume / grid.len as f64,
            radii,
        })
    }
    /// Connected components of the *swept* solvent volume. Distinct
    /// centre-accessible pockets may have overlapping shells. They share
    /// a mask component but remain separate probe trajectories.
    fn mask_regions(&self) -> Vec<(usize, usize)> {
        let grid = self.grid;
        let [nx, ny, nz] = grid.n;
        let mut used = vec![false; grid.len];
        let mut result = Vec::new();
        let mut stack = Vec::new();
        for i in 0..grid.len {
            if used[i] || self.owner[i] == 0 {
                continue;
            }
            let mut count = 0;
            let mut parts = BTreeSet::new();
            stack.push(i);
            while let Some(p) = stack.pop() {
                if used[p] {
                    continue;
                }
                let row = p / nx;
                let base = row * nx;
                let mut lo = p;
                while lo > base && self.owner[lo - 1] != 0 && !used[lo - 1] {
                    lo -= 1
                }
                let mut hi = p + 1;
                while hi < base + nx && self.owner[hi] != 0 && !used[hi] {
                    hi += 1
                }
                used[lo..hi].fill(true);
                let mut last = 0;
                for &id in &self.owner[lo..hi] {
                    if id != last {
                        parts.insert(id);
                        last = id
                    }
                }
                count += hi - lo;
                if lo == base && !used[base + nx - 1] && self.owner[base + nx - 1] != 0 {
                    stack.push(base + nx - 1)
                }
                if hi == base + nx && !used[base] && self.owner[base] != 0 {
                    stack.push(base)
                }
                let (y, z) = (row % ny, row / ny);
                for j in [
                    z * ny + (y + ny - 1) % ny,
                    z * ny + (y + 1) % ny,
                    ((z + nz - 1) % nz) * ny + y,
                    ((z + 1) % nz) * ny + y,
                ] {
                    let start = j * nx + (lo - base);
                    let mut ready = true;
                    for k in start..start + (hi - lo) {
                        if used[k] || self.owner[k] == 0 {
                            ready = true
                        } else if ready {
                            stack.push(k);
                            ready = false
                        }
                    }
                }
            }
            result.push((count, parts.len()))
        }
        result.sort_unstable_by(|a, b| b.cmp(a));
        result
    }
    fn report(&self, m: &Model, a: &Args, r: &mut Report, integrated: bool) {
        let n = self.grid.len as f64;
        let v = self.voxel;
        let count = self.cavities.iter().map(|x| x.volume).sum::<usize>();
        let through = self
            .cavities
            .iter()
            .filter(|x| !x.basis.is_empty())
            .map(|x| x.volume)
            .sum::<usize>();
        r.put("void_grid", self.grid.n);
        r.put("vdw_radii_A", &self.radii);
        r.metric("probe_radius_A", a.probe);
        r.metric("voxel_volume_A3", v);
        r.metric("packing_index", self.occupied as f64 / n);
        r.metric("vdw_volume_A3", self.occupied as f64 * v);
        r.metric("free_volume_A3", m.c.volume - self.occupied as f64 * v);
        r.metric("accessible_volume_A3", count as f64 * v);
        r.metric("accessible_fraction", count as f64 / n);
        r.metric("probe_center_volume_A3", self.center_count as f64 * v);
        r.count("accessible_centers", self.center_count);
        r.count("number_of_voids", self.cavities.len());
        r.metric("percolating_volume_A3", through as f64 * v);
        r.count(
            "channel_dimension",
            self.cavities
                .iter()
                .map(|x| x.basis.len())
                .max()
                .unwrap_or(0),
        );
        r.info("void_method","Periodic 6-neighbour probe-centre components, swept atomic-exclusion mask, positive-occupancy sites");
        let mut groups = Vec::new();
        for (i, c) in self.cavities.iter().enumerate() {
            groups.push(json!({"id":i+1,"center_voxels":c.centers,"voxels":c.volume,"volume_A3":v*c.volume as f64,
                "center_volume_A3":c.centers as f64*v,"voxel_face_area_A2":c.area,"centroid_fractional":c.centroid.as_slice(),
                "periodic_dimension":c.basis.len(),"channel_vectors":c.basis,"largest_sampled_radius_A":(c.max_radius>0.).then_some(c.max_radius),
                "largest_sphere_center":(c.max_radius>0.).then_some(c.max_xyz.as_slice()),"electrons":integrated.then_some(c.electrons)}))
        }
        r.put("voids", groups);
        r.put(
            "pockets",
            self.pockets
                .iter()
                .enumerate()
                .map(|(i, c)| {
                    json!({"id":i+1,"center_components":c.members,
            "complete_envelope_A3":c.voxels as f64*v})
                })
                .collect::<Vec<_>>(),
        );
        r.info("pocket_method","26-neighbour probe centres, complete envelopes can overlap. Accessible volume counts their union once.");
        r.metric(
            "largest_pocket_A3",
            self.pockets.iter().map(|p| p.voxels).max().unwrap_or(0) as f64 * v,
        );
        let regions = self.mask_regions();
        r.metric(
            "largest_mask_region_A3",
            regions.first().map_or(0., |p| p.0 as f64 * v),
        );
        r.put(
            "mask_regions",
            regions
                .iter()
                .map(|&(n, k)| json!({"voxels":n,"volume_A3":n as f64*v,"center_components":k}))
                .collect::<Vec<_>>(),
        );
    }
    fn fab(&self, m: &Model, calc: &Calc, fft: &[C]) -> Result<String> {
        let dmin = calc
            .obs
            .iter()
            .map(|o| m.c.d(o.h))
            .fold(f64::INFINITY, f64::min);
        let mut indices: BTreeSet<_> = enumerate(&m.c, &m.ops, dmin * (1. - 1e-8), true)?
            .into_iter()
            .collect();
        for x in &calc.obs {
            if !extinct(&m.ops, x.h) {
                indices.insert(canonical(&m.ops, x.h, true));
            }
        }
        let mut s = String::new();
        for h in indices {
            let [x, y, z] = h;
            let f = fft[self.grid.idx(h)] * self.voxel;
            ensure!(
                h.iter().all(|v| (-9999..=99999).contains(v)) && f.norm() < 999999.,
                "FAB field overflow"
            );
            writeln!(s, "{x:5}{y:5}{z:5}{:10.2}{:10.2}", f.re, f.im)?;
        }
        s.push_str("    0    0    0      0.00      0.00\n# Ariadne Do masked Fourier solvent contribution, e, per unit cell\n");
        if !self.cavities.is_empty() {
            s.push_str("loop_\n_ariadne_void_nr\n_ariadne_void_fractional_x\n_ariadne_void_fractional_y\n_ariadne_void_fractional_z\n_ariadne_void_volume_A3\n_ariadne_void_electrons\n");
            for (i, c) in self.cavities.iter().enumerate() {
                let p = c.centroid;
                writeln!(
                    s,
                    "{} {:.6} {:.6} {:.6} {:.3} {:.3}",
                    i + 1,
                    p.x,
                    p.y,
                    p.z,
                    c.volume as f64 * self.voxel,
                    c.electrons
                )?
            }
        }
        Ok(s)
    }
}
pub fn validate(m: &Model, a: &Args, r: &mut Report) -> Result<()> {
    let mut params = a.clone();
    params.probe = 1.2;
    params.grid = 0.2;
    params.radii = None;
    let grid = mesh(m, params.grid, None)?;
    let space = Space::build(m, &params, grid)?;
    let volumes = space.mask_regions();
    let largest = space.pockets.iter().map(|p| p.voxels).max().unwrap_or(0) as f64 * space.voxel;
    let union_largest = volumes.first().map_or(0., |v| v.0 as f64 * space.voxel);
    r.metric("largest_mask_region_A3", union_largest);
    r.metric("largest_pocket_A3", largest);
    r.count("validation_pockets", space.pockets.len());
    r.metric(
        "validation_mask_volume_A3",
        volumes.iter().map(|r| r.0).sum::<usize>() as f64 * space.voxel,
    );
    r.count("validation_mask_regions", volumes.len());
    let squeezed = r.info.contains_key("solvent_mask");
    if largest.round() > 30. || squeezed && largest > 0. {
        // Legacy validation can stop its detail calculation at a large pocket.
        // Keep our independently integrated envelope in both profiles.
        let large = !r.scientific() && largest > 350.;
        let l = if squeezed || large {
            'G'
        } else {
            crate::validation::grade(largest, [30., 100., 200.])
        };
        r.plat(
            if large {
                606
            } else if squeezed {
                605
            } else {
                601
            },
            l,
            format!("Largest solvent-accessible void {largest:.0} Å³"),
        );
        r.evidence(json!({"volume_A3":largest,"probe_radius_A":params.probe,"grid":space.grid.n,"number_of_pockets":space.pockets.len(),"method":"26-neighbour centre cluster and complete swept volume","largest_mask_region_A3":union_largest,"number_of_regions":volumes.len(),"solvent_declared":squeezed}))
    }
    if a.full {
        let mut detail = Report::default();
        space.report(m, &params, &mut detail, false);
        r.put(
            "validation_voids",
            json!({"info":detail.info,"metrics":detail.metrics,"tables":detail.data}),
        )
    }
    Ok(())
}
pub fn voids(m: &Model, a: &Args, r: &mut Report) -> Result<()> {
    let grid = mesh(m, a.grid, None)?;
    let space = Space::build(m, a, grid)?;
    space.report(m, a, r, false);
    if let Some(p) = &a.map {
        let v = space
            .owner
            .iter()
            .map(|&i| if i > 0 { 1. } else { 0. })
            .collect::<Vec<_>>();
        grid.ccp4(&m.c, &v, p, "solvent mask")?;
        r.info("map", p.display());
    }
    Ok(())
}
pub fn squeeze(
    m: &Model,
    block: &crate::cif::Block,
    calc: &Calc,
    a: &Args,
    r: &mut Report,
) -> Result<()> {
    let grid = mesh(m, a.grid, Some(calc))?;
    let mut space = Space::build(m, a, grid)?;
    ensure!(
        !space.cavities.is_empty(),
        "no accessible centers for this probe and grid"
    );
    let mut density = vec![0.; grid.len];
    let mut fft = vec![C::default(); grid.len];
    let mut history = Vec::new();
    let mut initial = 0.;
    let mut final_r = 0.;
    let select = a.map_selection == "observed";
    let mut last = 0.;
    for step in 0..=a.cycles {
        let mut num = 0.;
        let mut den = 0.;
        let mut coef = Vec::with_capacity(calc.obs.len());
        for (o, &f) in calc.obs.iter().zip(&calc.coeff) {
            if select && !o.strong(2.) || extinct(&m.ops, o.h) {
                coef.push(C::new(f64::NAN, 0.));
                continue;
            }
            let total = f + fft[grid.idx(o.h)] * space.voxel;
            let fc = total.norm();
            let fo = o.fo() / calc.scale;
            num += (fo - fc).abs();
            den += fo;
            coef.push(if fc > 1e-12 {
                total * ((fo - fc) / fc)
            } else {
                C::default()
            })
        }
        ensure!(den > 0., "no usable solvent reflections");
        final_r = num / den;
        if step == 0 {
            initial = final_r
        }
        let e = fft[0].re * space.voxel;
        history.push(json!({"cycle":step,"R1":final_r,"electrons":e,"delta_electrons":e-last}));
        last = e;
        if step == a.cycles {
            break;
        }
        let residual = grid.synthesize(m, calc, &coef, false);
        for (i, &owner) in space.owner.iter().enumerate() {
            if owner != 0 {
                density[i] += residual[i].re;
                if a.positive {
                    density[i] = density[i].max(0.)
                }
            }
            fft[i] = C::new(density[i], 0.);
        }
        grid.fft(&mut fft, true);
    }
    for (&id, &rho) in space.owner.iter().zip(&density) {
        if id != 0 {
            space.cavities[id as usize - 1].electrons += rho * space.voxel
        }
    }
    space.report(m, a, r, true);
    r.metric("solvent_electrons", last);
    r.metric("solvent_R1_before", initial);
    r.metric("solvent_R1_after", final_r);
    r.put("solvent_iterations", history);
    r.info("solvent_method","Iterative Fo amplitude projection within the periodic rolling-probe mask, fixed model scale");
    r.info(
        "density_constraint",
        if a.positive { "nonnegative" } else { "signed" },
    );
    if a.full {
        let values = calc
            .obs
            .iter()
            .map(|o| {
                let z = fft[grid.idx(o.h)] * space.voxel;
                json!({"hkl":o.h,"A":z.re,"B":z.im})
            })
            .collect::<Vec<Value>>();
        r.put("solvent_structure_factors", values);
    }
    if let Some(p) = &a.fab {
        files::save(p, space.fab(m, calc, &fft)?)?;
        r.info("fab", p.display())
    }
    grid.report(m, block, &density, a, r, "solvent")
}
