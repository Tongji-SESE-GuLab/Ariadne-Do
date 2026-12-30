//! Traverse only disorder choices actually reached by the priority comparison.
//! Group numbers are scoped to an assembly. A model can have many independent
//! solvents without producing a Cartesian product of irrelevant assignments.
use super::*;
use crate::interactions::protons::{self, Bridge};
use std::{borrow::Cow, cell::Cell, collections::BTreeMap};

#[derive(Default)]
struct Assembly {
    label: String,
    groups: Vec<Group>,
    consistent: bool,
}
struct Group {
    label: String,
    min: f64,
    max: f64,
}
pub(super) struct States<'a> {
    m: &'a Model,
    g: &'a Graph,
    assemblies: Vec<Assembly>,
    group: Vec<Option<(usize, usize)>>,
    bridges: Vec<Bridge>,
}

pub(super) struct View<'a> {
    base: &'a States<'a>,
    choices: &'a [(usize, usize)],
    missing: Cell<Option<usize>>,
    ambiguous: Cell<bool>,
}
impl View<'_> {
    fn included(&self, i: usize) -> bool {
        let site = self.base.m.images[i].site;
        let at = &self.base.m.atoms[site];
        let Some((a, b)) = self.base.group[site] else {
            if at.occ < 0.999 {
                self.ambiguous.set(true)
            }
            return true;
        };
        if let Some(&(_, chosen)) = self.choices.iter().find(|(id, _)| *id == a) {
            return chosen == b;
        }
        self.missing.set(Some(a));
        false
    }
    pub(super) fn neighbors(&self, i: usize) -> Cow<'_, [Edge]> {
        let list = &self.base.g.adj[i];
        if self.base.assemblies.is_empty()
            && list.iter().all(|e| self.base.m.atom(e.to).occ >= 0.999)
        {
            return Cow::Borrowed(list);
        }
        if list.iter().all(|e| self.included(e.to)) {
            Cow::Borrowed(list)
        } else {
            Cow::Owned(
                list.iter()
                    .copied()
                    .filter(|e| self.included(e.to))
                    .collect(),
            )
        }
    }
    /// An N···H···X bridge supplies one conditional direction at a pyramidal
    /// nitrogen. Never join separate molecular graphs through that proton.
    fn ligands(&self, i: usize) -> (Cow<'_, [Edge]>, Option<Value>) {
        let mut edges = self.neighbors(i);
        if edges.len() == 3 && self.base.m.atom(i).el == "N" {
            let mut contacts = self
                .base
                .bridges
                .iter()
                .flat_map(|b| [b.a, b.b].map(|e| (b, e)))
                .filter(|(_, e)| e.to == i);
            if let Some((b, e)) = contacts.next()
                && contacts.next().is_none()
                && self.included(b.h)
                && self.base.g.adj[b.h].is_empty()
            {
                edges.to_mut().push(e.reverse(b.h));
                return (edges, Some(b.geometry(self.base.m)));
            }
        }
        (edges, None)
    }
}
pub(super) struct Decisions {
    pub value: Option<Value>,
    pub alternatives: Option<Value>,
    pub exhausted: bool,
}
impl<'a> States<'a> {
    pub(super) fn new(m: &'a Model, g: &'a Graph) -> Self {
        let mut table = BTreeMap::<&str, BTreeMap<&str, (f64, f64)>>::new();
        for a in &m.atoms {
            if a.occ > 0. && !matches!(a.group.as_str(), "" | "0") {
                let range = table
                    .entry(&a.assembly)
                    .or_default()
                    .entry(&a.group)
                    .or_insert((a.occ, a.occ));
                range.0 = range.0.min(a.occ);
                range.1 = range.1.max(a.occ);
            }
        }
        let mut assemblies = Vec::new();
        let mut index = BTreeMap::new();
        for (key, groups) in table {
            if groups.len() < 2 {
                continue;
            }
            let mut assembly = Assembly {
                label: key.into(),
                ..Default::default()
            };
            for (label, (min, max)) in groups {
                index.insert((key, label), (assemblies.len(), assembly.groups.len()));
                assembly.groups.push(Group {
                    label: label.into(),
                    min,
                    max,
                })
            }
            let total = assembly
                .groups
                .iter()
                .map(|x| 0.5 * (x.min + x.max))
                .sum::<f64>();
            assembly.consistent = (1. - total).abs() <= 0.005
                && assembly.groups.iter().all(|x| x.max - x.min <= 0.005);
            assemblies.push(assembly)
        }
        let group = m
            .atoms
            .iter()
            .map(|x| index.get(&(x.assembly.as_str(), x.group.as_str())).copied())
            .collect();
        let bridges = if m
            .origin
            .iter()
            .any(|&i| m.atom(i).el == "N" && g.adj[i].len() >= 3)
        {
            protons::bridges(m, g)
        } else {
            vec![]
        };
        Self {
            m,
            g,
            assemblies,
            group,
            bridges,
        }
    }

    pub(super) fn resolve(&self, i: usize) -> Decisions {
        let mut out = Decisions {
            value: None,
            alternatives: None,
            exhausted: false,
        };
        if !matches!(
            self.m.atom(i).el.as_str(),
            "C" | "Si" | "Ge" | "N" | "P" | "As" | "S" | "Se" | "B" | "Sn"
        ) || self.g.adj[i].len() < 3
            || self.g.adj[i].len() > 48
        {
            return out;
        }
        let mut pending = vec![Vec::new()];
        let mut rows = Vec::new();
        let mut visits = 0;
        while let Some(choices) = pending.pop() {
            visits += 1;
            let view = View {
                base: self,
                choices: &choices,
                missing: Cell::new(None),
                ambiguous: Cell::new(false),
            };
            let present = view.included(i);
            let mut value = None;
            if present {
                let (edges, bridge) = view.ligands(i);
                value = center(self.m, &view, i, &edges, self.g.component[i] + 1);
                if let (Some(hand), Some(ev)) = (&mut value, bridge) {
                    hand["shared_proton_direction"] = ev;
                }
            }
            if let Some(id) = view.missing.get() {
                let width = self.assemblies[id].groups.len();
                if visits + pending.len() + width > 128 {
                    out.exhausted = true;
                    return out;
                }
                for k in (0..width).rev() {
                    let mut next = choices.clone();
                    next.push((id, k));
                    pending.push(next)
                }
                continue;
            }
            if choices.is_empty() {
                if !view.ambiguous.get() {
                    out.value = value
                }
                return out;
            }
            let mut primary = true;
            let mut consistent = !view.ambiguous.get();
            let selection=choices.iter().map(|&(a,k)|{
                let entry=&self.assemblies[a];let group=&entry.groups[k];
                primary &= group.min>0.5;
                consistent &= entry.consistent;
                json!({"assembly":entry.label,"group":group.label,"occupancy_range":[group.min,group.max],
                    "occupancy_consistent":entry.consistent})
            }).collect::<Vec<_>>();
            if let Some(ref mut hand) = value {
                hand["disorder_selection"] = json!(selection);
                hand["assignment"] = json!("conditional");
            }
            if primary && consistent {
                out.value = value.clone()
            }
            rows.push(
                json!({"selection":selection,"site_present":present,"major":primary&&consistent,
                "occupancies_resolved":consistent,"result":value}),
            );
        }
        if rows.iter().any(|r| !r["result"].is_null()) {
            let first = &rows[0]["result"]["descriptor"];
            let invariant = !first.is_null()
                && rows.iter().all(|row| {
                    row["result"]["descriptor"] == *first && row["occupancies_resolved"] == true
                });
            if invariant && out.value.is_none() {
                out.value = Some(rows[0]["result"].clone())
            }
            if let Some(ref mut hand) = out.value {
                hand["assignment"] = json!(if invariant {
                    "invariant across modelled alternatives"
                } else {
                    "major conformation"
                });
            }
            out.alternatives =
                Some(json!({"atom":self.m.label(i),"invariant":invariant,"states":rows}));
        }
        out
    }
}
