//! Periodic rolling spheres in a general unit cell. The direct basis is
//! upper triangular, so at fixed (y,z) a Cartesian ball cuts the integer
//! x line in a single interval. All operations include periodic images.
use crate::{fourier::Grid, graph::Bins, lattice::*, model::Model};
use anyhow::{Result, ensure};
use std::collections::BTreeMap;

pub const FREE: u8 = 0;
const SHELL: u8 = 1;
pub const ATOM: u8 = 2;

#[inline]
fn spans(lo: i32, hi: i32, n: usize, mut apply: impl FnMut(usize, usize)) {
    if hi < lo {
        return;
    }
    let len = (hi - lo + 1) as usize;
    if len >= n {
        apply(0, n);
        return;
    }
    let a = lo.rem_euclid(n as i32) as usize;
    let b = a + len;
    apply(a, b.min(n));
    if b > n {
        apply(0, b - n)
    }
}
fn basis(c: &Cell, g: Grid) -> M {
    c.a * M::from_diagonal(&V::from_fn(|j, _| 1. / g.n[j] as f64))
}
/// Atoms and probe-exclusion shells use the same strict sign convention
/// as the single precision surface in the original direct sum.
pub fn surface(m: &Model, g: Grid, radii: &BTreeMap<String, f64>, probe: f64) -> Result<Vec<u8>> {
    let mut mask = vec![FREE; g.len];
    let shape = V::from_fn(|j, _| g.n[j] as f64);
    let a = basis(&m.c, g);
    let dx = a[(0, 0)];
    let nx = g.n[0];
    let mut budget = 500_000_000u64;
    for im in &m.images {
        let site = &m.atoms[im.site];
        if site.occ <= 0. {
            continue;
        }
        let rad = radii[&site.el];
        let r = rad + probe;
        let p = im.p.component_mul(&shape);
        let bound = r * m.c.recip.component_mul(&shape);
        let lo = ivec((p - bound).map(|v| v.ceil()));
        let hi = ivec((p + bound).map(|v| v.floor()));
        let work = (hi[1] - lo[1] + 1) as u64 * (hi[2] - lo[2] + 1) as u64;
        ensure!(
            work <= budget,
            "excessive number of atomic cross sections, increase --grid"
        );
        budget -= work;
        for z in lo[2]..=hi[2] {
            for y in lo[1]..=hi[1] {
                let v = a * V::new(-p.x, y as f64 - p.y, z as f64 - p.z);
                let yz = v.y * v.y + v.z * v.z;
                if yz > r * r {
                    continue;
                }
                let start = g.idx([0, y, z]);
                let row = &mut mask[start..start + nx];
                for (radius, flag) in [(r, SHELL), (rad, ATOM)] {
                    if radius * radius < yz || flag == SHELL && probe == 0. {
                        continue;
                    }
                    let w = (radius * radius - yz).sqrt();
                    // Refine the endpoints with the original arithmetic. An
                    // atom exactly on the surface is outside the open ball.
                    let mut left = ((-w - v.x) / dx - 1e-7).ceil() as i32;
                    let mut right = ((w - v.x) / dx + 1e-7).floor() as i32;
                    let inside = |x: i32| {
                        let d2 = (v.x + x as f64 * dx).powi(2) + v.y * v.y + v.z * v.z;
                        let dist = (d2.sqrt() - rad) as f32;
                        if flag == ATOM {
                            dist < 0.
                        } else {
                            dist < probe as f32
                        }
                    };
                    while left <= right && !inside(left) {
                        left += 1
                    }
                    while left <= right && !inside(right) {
                        right -= 1
                    }
                    spans(left, right, nx, |u, w| {
                        if flag == ATOM {
                            row[u..w].fill(ATOM)
                        } else {
                            for v in &mut row[u..w] {
                                *v = (*v).max(SHELL)
                            }
                        }
                    })
                }
            }
        }
    }
    Ok(mask)
}

#[derive(Clone, Copy, Debug)]
struct Run {
    lo: i32,
    hi: i32,
    id: u32,
}
#[derive(Clone, Copy)]
struct Slice {
    y: i32,
    z: i32,
    lo: i32,
    hi: i32,
    origin: f64,
    yz2: f64,
}
fn sections(c: &Cell, g: Grid, probe: f64) -> Result<Vec<Slice>> {
    let a = basis(c, g);
    let dx = a[(0, 0)];
    let n = V::from_fn(|k, _| g.n[k] as f64);
    let bound = ivec((probe * c.recip.component_mul(&n)).map(|x| (x + 1e-7).floor()));
    ensure!(
        (2 * bound[1] + 1) as u64 * ((2 * bound[2] + 1) as u64) < 8_000_000,
        "probe too large for periodic grid"
    );
    let mut out = Vec::new();
    for z in -bound[2]..=bound[2] {
        for y in -bound[1]..=bound[1] {
            let v = a * V::new(0., y as f64, z as f64);
            let yz2 = v.y * v.y + v.z * v.z;
            let limit = probe * probe + 1e-10;
            if yz2 > limit {
                continue;
            }
            let w = (limit - yz2).sqrt();
            let l = ((-w - v.x) / dx - 1e-8).ceil() as i32;
            let h = ((w - v.x) / dx + 1e-8).floor() as i32;
            let mut lo = l.max(-bound[0]);
            let mut hi = h.min(bound[0]);
            let inside = |x: i32| (a * vec([x, y, z])).norm_squared() <= limit;
            while lo <= hi && !inside(lo) {
                lo += 1
            }
            while lo <= hi && !inside(hi) {
                hi -= 1
            }
            if lo <= hi {
                out.push(Slice {
                    y,
                    z,
                    lo,
                    hi,
                    origin: v.x,
                    yz2,
                })
            }
        }
    }
    Ok(out)
}
fn runs(g: Grid, ids: &[u32]) -> (Vec<usize>, Vec<Run>) {
    let mut start = Vec::new();
    let mut rows = Vec::new();
    for row in ids.chunks_exact(g.n[0]) {
        start.push(rows.len());
        let mut i = 0;
        while i < row.len() {
            let id = row[i];
            let lo = i;
            i += 1;
            while i < row.len() && row[i] == id {
                i += 1
            }
            if id != 0 {
                rows.push(Run {
                    lo: lo as i32,
                    hi: i as i32 - 1,
                    id,
                })
            }
        }
    }
    start.push(rows.len());
    (start, rows)
}
/// Pocket volumes use face, edge and corner adjacency of probe
/// centres. Transport and electron assignment keep face adjacency.
/// A pocket owns its full swept envelope, even where a different
/// pocket can also place the outer surface of a probe.
pub struct Pocket {
    pub members: Vec<usize>,
    pub voxels: usize,
}
fn clusters(
    g: Grid,
    ids: &[u32],
    starts: &[usize],
    segments: &[Run],
    components: usize,
) -> (Vec<Pocket>, Vec<usize>) {
    let [nx, ny, nz] = g.n;
    let mut parent: Vec<_> = (0..components).collect();
    fn root(p: &mut [usize], mut i: usize) -> usize {
        while p[i] != i {
            p[i] = p[p[i]];
            i = p[i]
        }
        i
    }
    // Previous half of the Moore neighbourhood. Face adjacency along
    // the current line is already accounted for in the centre labels.
    for (row, bounds) in starts.windows(2).enumerate() {
        if bounds[0] == bounds[1] {
            continue;
        }
        let (y, z) = (row % ny, row / ny);
        let prev = (z + nz - 1) % nz * ny;
        let left = (y + ny - 1) % ny;
        for near in [z * ny + left, prev + left, prev + y, prev + (y + 1) % ny] {
            if starts[near] == starts[near + 1] {
                continue;
            }
            let line = &ids[near * nx..(near + 1) * nx];
            for a in &segments[bounds[0]..bounds[1]] {
                spans(a.lo - 1, a.hi + 1, nx, |u, v| {
                    let mut last = 0u32;
                    for &id in &line[u..v] {
                        if id != 0 && id != a.id && id != last {
                            let l = root(&mut parent, a.id as usize - 1);
                            let r = root(&mut parent, id as usize - 1);
                            if l != r {
                                parent[l.max(r)] = l.min(r)
                            }
                        }
                        last = id
                    }
                })
            }
        }
    }
    let mut pockets = Vec::<Pocket>::new();
    let mut group = vec![0; components];
    for i in 0..components {
        let j = root(&mut parent, i);
        if j == i {
            group[i] = pockets.len();
            pockets.push(Pocket {
                members: vec![],
                voxels: 0,
            })
        } else {
            group[i] = group[j]
        }
        pockets[group[i]].members.push(i + 1);
    }
    for a in segments {
        pockets[group[a.id as usize - 1]].voxels += (a.hi - a.lo + 1) as usize
    }
    (pockets, group)
}
/// A single connected component only needs the union of its translated
/// intervals. Where different channels share a shell, resolve ownership
/// by the nearest centre in the full metric, then its linear grid index.
pub fn dilate(
    c: &Cell,
    g: Grid,
    probe: f64,
    surface: &[u8],
    ids: &mut [u32],
    components: usize,
) -> Result<Vec<Pocket>> {
    if components == 0 {
        return Ok(Vec::new());
    }
    if probe <= 0. {
        let (start, runs) = runs(g, ids);
        return Ok(clusters(g, ids, &start, &runs, components).0);
    }
    let off = sections(c, g, probe)?;
    let [nx, ny, nz] = g.n;
    let dx = c.a[(0, 0)] / nx as f64;
    let (starts, segments) = runs(g, ids);
    let active = starts.windows(2).filter(|p| p[1] > p[0]).count();
    ensure!(
        active.saturating_mul(off.len()) < 800_000_000,
        "too many probe line sections, increase --grid"
    );
    // Each source row is read from an immutable run table. A swept
    // voxel can never seed another dilation.
    if components == 1 {
        // In a connected channel the label is known. Gather whole intervals
        // per destination line, stopping once its entire shell is covered.
        let mut sections = off;
        sections.sort_by(|p, q| p.yz2.total_cmp(&q.yz2));
        let mut ends = vec![0usize; nx];
        for (row, (output, mask)) in ids
            .chunks_exact_mut(nx)
            .zip(surface.chunks_exact(nx))
            .enumerate()
        {
            let Some(left) = mask.iter().position(|&v| v == SHELL) else {
                continue;
            };
            let right = mask.iter().rposition(|&v| v == SHELL).unwrap() + 1;
            ends[left..right].fill(0);
            let (y, z) = ((row % ny) as i32, (row / ny) as i32);
            let mut covered = left;
            for f in &sections {
                let src = (z - f.z).rem_euclid(nz as i32) as usize * ny
                    + (y - f.y).rem_euclid(ny as i32) as usize;
                for run in &segments[starts[src]..starts[src + 1]] {
                    spans(run.lo + f.lo, run.hi + f.hi, nx, |lo, hi| {
                        if hi <= covered || lo >= right {
                            return;
                        }
                        if lo <= covered {
                            covered = hi
                        } else {
                            ends[lo] = ends[lo].max(hi)
                        }
                    });
                }
                if covered >= right {
                    break;
                }
            }
            for x in left..right {
                covered = covered.max(ends[x]);
                if x < covered && mask[x] == SHELL {
                    output[x] = 1
                }
            }
        }
        return Ok(vec![Pocket {
            members: vec![1],
            voxels: ids.iter().filter(|v| **v != 0).count(),
        }]);
    }
    let (mut pockets, group) = clusters(g, ids, &starts, &segments, components);
    // Distinct pore components rarely share their entire swept shells.
    // Rasterise each union first. Only genuinely competing samples need
    // distances. Temporary distances are bounded by one x-line.
    let mut by_id = vec![Vec::new(); components];
    for (src, bounds) in starts.windows(2).enumerate() {
        for &run in &segments[bounds[0]..bounds[1]] {
            by_id[run.id as usize - 1].push((src, run));
        }
    }
    let mut ends = vec![0u32; g.len];
    let mut marked = vec![false; ny * nz];
    let mut touched = Vec::<usize>::new();
    let mut conflict = vec![false; ny * nz];
    const TIE: u32 = u32::MAX;
    let mut seen = if pockets.len() < components {
        vec![0u32; g.len]
    } else {
        Vec::new()
    };
    for pocket in &mut pockets {
        for &member in &pocket.members {
            let source = &by_id[member - 1];
            let id = member as u32;
            let label = (group[member - 1] + 1) as u32;
            for &(src, run) in source {
                let (y, z) = ((src % ny) as i32, (src / ny) as i32);
                for f in &off {
                    let row = (z + f.z).rem_euclid(nz as i32) as usize * ny
                        + (y + f.y).rem_euclid(ny as i32) as usize;
                    if !marked[row] {
                        touched.push(row);
                        marked[row] = true
                    }
                    spans(run.lo + f.lo, run.hi + f.hi, nx, |u, v| {
                        let p = &mut ends[row * nx + u];
                        *p = (*p).max(v as u32)
                    })
                }
            }
            for row in touched.drain(..) {
                marked[row] = false;
                let mut edge = 0;
                for x in 0..nx {
                    let j = row * nx + x;
                    edge = edge.max(ends[j] as usize);
                    ends[j] = 0;
                    if x >= edge || surface[j] == ATOM {
                        continue;
                    }
                    // Centres from a different pocket can also fall in the
                    // envelope, e.g. in a skew cell. Count that intersection
                    // here, retaining the original label for transport.
                    if surface[j] == FREE && group[ids[j] as usize - 1] == group[member - 1] {
                        continue;
                    }
                    if seen.is_empty() {
                        pocket.voxels += 1
                    } else if seen[j] != label {
                        seen[j] = label;
                        pocket.voxels += 1
                    }
                    if surface[j] == FREE {
                        continue;
                    }
                    if ids[j] == 0 {
                        ids[j] = id
                    } else {
                        ids[j] = TIE;
                        conflict[row] = true
                    }
                }
            }
        }
    }
    drop(seen);
    drop(ends);
    let mut nearest = vec![(f64::INFINITY, usize::MAX, 0u32); nx];
    let mut pending = Vec::new();
    for (row, &overlap) in conflict.iter().enumerate() {
        if !overlap {
            continue;
        }
        let (y, z) = ((row % ny) as i32, (row / ny) as i32);
        pending.clear();
        for x in 0..nx {
            if ids[row * nx + x] == TIE {
                pending.push(x);
                nearest[x] = (f64::INFINITY, usize::MAX, 0u32)
            }
        }
        for f in &off {
            let src = (z - f.z).rem_euclid(nz as i32) as usize * ny
                + (y - f.y).rem_euclid(ny as i32) as usize;
            for run in &segments[starts[src]..starts[src + 1]] {
                let left = run.lo + f.lo;
                let right = run.hi + f.hi;
                let offset = (f.origin / dx + 0.5 - 1e-12).floor() as i32;
                let mut v = left;
                while v <= right {
                    let begin = v.rem_euclid(nx as i32) as usize;
                    let len = (nx - begin).min((right - v + 1) as usize);
                    let start = pending.partition_point(|&x| x < begin);
                    for &x in &pending[start..] {
                        if x >= begin + len {
                            break;
                        }
                        let tx = v + (x - begin) as i32;
                        let sx = (tx + offset).clamp(run.lo, run.hi);
                        let d2 = (dx * (tx - sx) as f64 + f.origin).powi(2) + f.yz2;
                        let center = src * nx + sx as usize;
                        let (best, k, _) = nearest[x];
                        if d2 < best - 1e-12 || (d2 - best).abs() <= 1e-12 && center < k {
                            nearest[x] = (d2, center, run.id)
                        }
                    }
                    v += len as i32;
                }
            }
        }
        for &x in &pending {
            let id = nearest[x].2;
            ensure!(id != 0, "unresolved overlapping shell");
            ids[row * nx + x] = id
        }
    }
    Ok(pockets)
}

/// Largest sampled sphere per centre component. A VDW sphere at distance d
/// from a sample provides an upper bound d - radius on its clearance. For
/// every x in its intersection with the incumbent expanded sphere the same
/// witness proves the sample cannot improve the incumbent. Recursively
/// evaluating just the gaps is exact on the selected grid.
pub fn largest(
    m: &Model,
    g: Grid,
    radii: &BTreeMap<String, f64>,
    ids: &[u32],
    count: usize,
    probe: f64,
) -> Vec<Option<(f64, usize)>> {
    let mut best: Vec<Option<(f64, usize)>> = vec![None; count];
    if count == 0 {
        return best;
    }
    let rad: Vec<_> = m
        .atoms
        .iter()
        .map(|a| if a.occ > 0. { radii[&a.el] } else { 0. })
        .collect();
    let max_rad = rad.iter().copied().fold(0., f64::max);
    if max_rad == 0. {
        return best;
    }
    let cap = probe.max(2.) + 1.5;
    let bins = Bins::new(m, cap + max_rad);
    let dx = m.c.a[(0, 0)] / g.n[0] as f64;
    let nearest = |p: V| {
        let mut value = cap;
        let mut witness = None;
        bins.neighbors(p, |j| {
            let im = &m.images[j];
            let r = rad[im.site];
            if r == 0. {
                return;
            }
            m.c.shifts(im.p - p, r + value, |_, d, n| {
                if n - r < value {
                    value = n - r;
                    witness = Some((d, r))
                }
            });
        });
        if let Some((v, r)) = witness {
            return (value, v, r);
        }
        // A sample deep in an open pore can be beyond the index radius.
        // The full cell nearest-image search gives an exact initial bound.
        let mut best = (f64::INFINITY, V::zeros(), 0.);
        for im in &m.images {
            let r = rad[im.site];
            if r == 0. {
                continue;
            }
            let delta = im.p - p;
            if best.0.is_finite()
                && (0..3).any(|k| {
                    (delta[k] - delta[k].round()).abs() > (best.0 + r) * m.c.recip[k] + 1e-12
                })
            {
                continue;
            }
            let (_, v, d) = m.c.nearest(delta);
            if d - r < best.0 {
                best = (d - r, v, r)
            }
        }
        best
    };
    let (starts, segments) = runs(g, ids);
    let mut stack = Vec::new();
    let nx = g.n[0];
    // Seed with a coarse subset then retain every unpruned grid point.
    let mut visit = |row: usize, run: Run, seed: bool| {
        let slot = &mut best[run.id as usize - 1];
        stack.push((run.lo, run.hi));
        while let Some((lo, hi)) = stack.pop() {
            let mid = (lo + hi) / 2;
            let i = row * nx + mid as usize;
            let (d, v, r) = nearest(g.frac(i));
            let (incumbent, k) = slot.unwrap_or((f64::NEG_INFINITY, usize::MAX));
            if d > incumbent + 1e-12 || (d - incumbent).abs() <= 1e-12 && i < k {
                *slot = Some((d, i))
            }
            if seed || lo == hi {
                continue;
            }
            let (value, at) = slot.unwrap();
            // Leave numerical ties on the earlier side available for a
            // deterministic first-grid-index tie break.
            let limit = value + r
                - if row * nx + (lo as usize) < at {
                    2e-12
                } else {
                    0.
                };
            let w = (limit * limit - v.y * v.y - v.z * v.z).max(0.).sqrt();
            let first = mid + ((v.x - w) / dx + 1e-10).ceil() as i32;
            let last = mid + ((v.x + w) / dx - 1e-10).floor() as i32;
            if first.min(mid) > lo {
                stack.push((lo, first.min(mid) - 1))
            }
            if last.max(mid) < hi {
                stack.push((last.max(mid) + 1, hi))
            }
        }
    };
    for (row, range) in starts.windows(2).enumerate().step_by(41) {
        for &run in &segments[range[0]..range[1]] {
            visit(row, run, true)
        }
    }
    for (row, range) in starts.windows(2).enumerate() {
        for &run in &segments[range[0]..range[1]] {
            visit(row, run, false)
        }
    }
    best
}
