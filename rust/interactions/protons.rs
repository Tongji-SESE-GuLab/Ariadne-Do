//! Symmetric and near-symmetric X···H···Y contacts. Keep these out of the
//! covalent graph. A shared proton must not fuse two molecules into one.
use super::*;

#[derive(Clone, Copy)]
pub(crate) struct Bridge {
    pub h: usize,
    pub a: Edge,
    pub b: Edge,
}

impl Bridge {
    pub fn geometry(&self, m: &Model) -> Value {
        let (a, b) = (self.a, self.b);
        json!({"a":m.trace(a.to,a.s),"h":m.trace(self.h,[0;3]),"b":m.trace(b.to,b.s),
            "AH_A":a.d,"HB_A":b.d,"AB_A":(a.delta-b.delta).norm(),
            "AHB_deg":angle(a.delta,b.delta),"asymmetry_A":(a.d-b.d).abs()})
    }
}

/// Work with physical images. Two neighbours can have the same site label.
pub(crate) fn bridges(m: &Model, g: &Graph) -> Vec<Bridge> {
    let mut result = Vec::new();
    let bins = Bins::new(m, 1.45);
    for (i, im) in m.images.iter().enumerate() {
        let h = m.atom(i);
        if !h.h() || h.occ < 0.5 || g.adj[i].iter().any(|e| e.d < 1.10) {
            continue;
        }
        let mut ends = Vec::new();
        bins.neighbors(im.p, |j| {
            let a = m.atom(j);
            if !matches!(a.el.as_str(), "N" | "O") || a.occ < 0.5 || a.exclusive(h) {
                return;
            }
            m.c.shifts(m.images[j].p - im.p, 1.45, |s, delta, d| {
                if d >= 1.10 {
                    ends.push(Edge { to: j, s, d, delta })
                }
            })
        });
        if let &[a, b] = ends.as_slice() {
            let sep = (a.delta - b.delta).norm();
            if (2.20..=2.75).contains(&sep)
                && (a.d - b.d).abs() <= 0.25
                && !m.atom(a.to).exclusive(m.atom(b.to))
                && angle(a.delta, b.delta) >= 155.
            {
                result.push(Bridge { h: i, a, b })
            }
        }
    }
    result
}

pub(crate) fn analyze(m: &Model, rows: &[Bridge], exp: bool, r: &mut Report) {
    let mut table = Vec::new();
    for row in rows {
        if m.origin[m.images[row.h].site] != row.h {
            continue;
        }
        let ev = row.geometry(m);
        if exp && r.era() >= 202001 {
            for e in [row.a, row.b] {
                let atom = m.atom(e.to);
                r.plat(
                    if atom.el == "N" { 777 } else { 778 },
                    'G',
                    format!(
                        "Possible shared proton {} -- {} {:.4} A",
                        atom.label,
                        m.label(row.h),
                        e.d
                    ),
                );
                r.evidence(json!({"donor":m.trace(e.to,e.s),"hydrogen":ev["h"],"distance_A":e.d,"bridge":ev}))
            }
        }
        table.push(ev)
    }
    if !table.is_empty() {
        r.count("shared_proton_candidates", table.len());
        r.put("shared_protons", table)
    }
}
