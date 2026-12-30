//! Workbench dataset list. Closing a view only affects the session.
//! The selected row is the reference for every marked source.
use super::*;
use crate::xprep::series::Source;
use std::collections::BTreeSet;

pub(super) const PAGE: usize = 8;
#[derive(Default)]
pub(super) struct Rack {
    marked: BTreeSet<usize>,
    closed: Vec<(Args, Report)>,
    model: usize,
}
const MODELS: [&str; 3] = ["constant", "isotropic", "anisotropic"];

impl App {
    pub(super) fn dataset_title(&self, i: usize) -> String {
        let active = if self.active == i { "●" } else { " " };
        let mark = if self.rack.marked.contains(&i) {
            "+"
        } else {
            " "
        };
        let r = &self.doc.reports[i];
        let name = r.info.get("workspace_label").cloned().unwrap_or_else(|| {
            Path::new(&r.file)
                .file_name()
                .unwrap_or_default()
                .to_string_lossy()
                .into_owned()
        });
        let kind = if r.error {
            "error"
        } else if self.sources[i].merge {
            "merged"
        } else {
            r.info.get("command").map_or("input", String::as_str)
        };
        format!("{active}{mark} {:>2}  {name}  ·  {kind}", i + 1)
    }
    pub(super) fn dataset_detail(&self, i: usize) -> String {
        let r = &self.doc.reports[i];
        let a = &self.sources[i];
        let mut lines = vec![self.dataset_title(i), r.file.clone()];
        if let Some(f) = a.hkl.as_ref().or(a.fcf.as_ref()) {
            lines.push(f.clone())
        }
        if !r.block.is_empty() {
            lines.push(format!("Block    {}", r.block))
        }
        if let Some(sg) = r.info.get("space_group") {
            lines.push(format!("Space group    {sg}"))
        }
        if let Some(c) = r.data.get("cell") {
            lines.push(format!("Cell    {}", numeric_array(c)))
        }
        for (k, title) in [
            ("observations", "Observations"),
            ("export_rows", "Output rows"),
            ("Rint", "Rint"),
            ("R1_gt", "R1 gt"),
        ] {
            if let Some(v) = r.metrics.get(k) {
                lines.push(format!("{title}    {}", output::num(*v)))
            }
        }
        if r.error {
            if let Some(e) = r.findings.last() {
                lines.push(e.message.clone())
            }
        }
        if !a.combine.is_empty() {
            lines.push(format!("Combined    {} sources", a.combine.len() + 1))
        }
        lines.push(format!(
            "\nPrimary    {}\nExtra sets    {}\nScale    {}",
            i + 1,
            self.rack.marked.iter().filter(|&&j| j != i).count(),
            MODELS[self.rack.model]
        ));
        lines.push("\nSpace   Mark other sources\nEnter   Activate this view\nn   Name    x   Close    z   Restore\np   Write data    o   Open files\n\ny   Compare intensities\nl   Scale and merge    t   Scale model\n\nFits, models and reports stay open.\nClosing a row leaves its files intact.".into());
        lines.join("\n")
    }
    pub(super) fn dataset_index(&self) -> Result<usize> {
        match self.items.get(self.sel) {
            Some(Item::Dataset(i)) => Ok(*i),
            _ => bail!("select a dataset"),
        }
    }
    pub(super) fn rename_dataset(&mut self, label: &str) -> Result<()> {
        ensure!(
            label.chars().count() <= 80 && !label.chars().any(char::is_control),
            "use up to 80 visible characters"
        );
        let i = self.dataset_index()?;
        let r = &mut self.doc.reports[i];
        if label.is_empty() {
            r.info.remove("workspace_label");
        } else {
            r.info("workspace_label", label)
        }
        self.query.clear();
        self.sel = i;
        self.refresh()?;
        self.status = "Dataset label updated".into();
        Ok(())
    }
    pub(super) fn close_dataset(&mut self) -> Result<()> {
        let i = self.dataset_index()?;
        self.rack
            .closed
            .push((self.sources.remove(i), self.doc.reports.remove(i)));
        if i < self.active || self.active == self.sources.len() {
            self.active = self.active.saturating_sub(1)
        }
        self.rack.marked = self
            .rack
            .marked
            .iter()
            .filter(|&&j| j != i)
            .map(|&j| if j > i { j - 1 } else { j })
            .collect();
        self.refresh()?;
        self.status = "View closed    z  restore    Files unchanged".into();
        Ok(())
    }
    pub(super) fn restore_dataset(&mut self) -> Result<()> {
        let (a, r) = self.rack.closed.pop().context("no closed views")?;
        self.sources.push(a);
        self.doc.reports.push(r);
        self.active = self.sources.len() - 1;
        self.switch(PAGE)?;
        self.status = "Restored dataset".into();
        Ok(())
    }
    fn source_args(&self, i: usize) -> Result<Args> {
        let src = &self.sources[i];
        let r = &self.doc.reports[i];
        ensure!(
            !r.error,
            "open a valid reflection dataset or supply the missing cell with :xprep --cell ..."
        );
        ensure!(
            src.command != "evidence" && !is_job(Path::new(&src.files[0])),
            "open the original reflection dataset"
        );
        let mut a = if src.command == "xprep" {
            src.clone()
        } else {
            Source::from_args(src, None).args()?
        };
        a.command = "xprep".into();
        a.session = true;
        a.json = false;
        a.pretty = false;
        a.table = None;
        a.output = None;
        a.format = None;
        a.out_dir = None;
        a.engine = "native".into();
        a.dataset_name = r
            .info
            .get("workspace_label")
            .filter(|x| {
                x.len() <= 60
                    && x.chars()
                        .all(|c| c.is_ascii_alphanumeric() || "_.-".contains(c))
            })
            .cloned()
            .or(a.dataset_name);
        Ok(a)
    }
    pub(super) fn write_dataset(&mut self, path: &str) -> Result<()> {
        ensure!(!path.is_empty(), "provide a new filename or directory");
        let mut a = self.source_args(self.dataset_index()?)?;
        if Path::new(path).extension().is_none() {
            a.out_dir = Some(PathBuf::from(path))
        } else {
            let ext = files::extension(path);
            ensure!(
                matches!(
                    ext.as_str(),
                    "mtz" | "hkl" | "sca" | "xds" | "csv" | "axl" | "ariadnexl" | "json"
                ),
                "choose CSV, MTZ, HKL, XDS, SCA or AriadneXL JSON"
            );
            a.output = Some(PathBuf::from(path));
            if ext == "json" {
                a.format = Some("ariadnexl".to_string())
            }
        }
        let report = crate::xprep::run(&a.files[0], &a)?;
        if let Some(p) = &a.output {
            files::save(
                p,
                output::render(&Document::new(vec![report]), &a, &a.output_format())?,
            )?;
        }
        self.status = format!("Wrote dataset   {path}");
        Ok(())
    }
    pub(super) fn select_dataset(&mut self, i: usize) -> Result<()> {
        self.active = i;
        self.filter = None;
        self.switch(if self.doc.reports[i].error { 1 } else { 0 })
    }
    pub(super) fn mark_dataset(&mut self) -> Result<()> {
        let i = self.dataset_index()?;
        if !self.rack.marked.remove(&i) {
            self.rack.marked.insert(i);
        }
        self.refresh()?;
        self.status = "Select the primary row, then y to compare or l to combine".into();
        Ok(())
    }
    pub(super) fn next_scale(&mut self) {
        self.rack.model = (self.rack.model + 1) % MODELS.len();
        self.status = format!("Scale model   {}", MODELS[self.rack.model]);
    }
    pub(super) fn calculate_series(&mut self, merge: bool) -> Result<()> {
        let i = self.dataset_index()?;
        let mut a = self.source_args(i)?;
        ensure!(
            a.combine.is_empty(),
            "write the combined intensities first with p, then open the saved dataset"
        );
        a.correlate.clear();
        let mut selected = BTreeSet::new();
        let mut paths = Vec::new();
        for j in std::iter::once(i).chain(self.rack.marked.iter().copied().filter(|&j| j != i)) {
            let src = self.source_args(j)?;
            let r = &self.doc.reports[j];
            let path = src
                .hkl
                .as_ref()
                .or(src.fcf.as_ref())
                .unwrap_or(&src.files[0]);
            let id = (
                Path::new(path).canonicalize()?,
                src.dataset.clone(),
                src.columns.clone(),
                if src.hkl.is_some() || src.fcf.is_some() {
                    None
                } else {
                    src.block.clone()
                },
            );
            ensure!(
                selected.insert(id),
                "the same measurements were selected twice"
            );
            ensure!(
                src.hklf != Some(5) && r.data.get("experiment").is_none_or(|s| s["hklf"] != 5),
                "use independent HKLF4 measurements"
            );
            if j == i {
                continue;
            }
            ensure!(
                src.combine.is_empty()
                    && !src.scale_batches
                    && !src.merge
                    && !src.normalize_sigmas
                    && src.reject_sigma.is_none()
                    && src.shape.is_none()
                    && src.free_from.is_none()
                    && src.holdout.is_none()
                    && src.selection.is_none()
                    && src.twin_law.is_none()
                    && !src.p1
                    && src.supercell.is_none()
                    && !src.omit_absent,
                "write processed source {} using p, then open the calibrated measurements",
                j + 1
            );
            let desc = Source::from_args(&src, r.info.get("workspace_label").cloned());
            paths.push(serde_json::to_string(&desc)?)
        }
        ensure!(
            !paths.is_empty() || merge,
            "mark another row with Space and highlight the primary dataset"
        );
        ensure!(paths.len() <= 16, "choose up to 16 extra datasets");
        if merge {
            a.merge = true;
            a.merge_identical = false;
            a.combine = paths;
            if !a.combine.is_empty() {
                a.scale_model = MODELS[self.rack.model].into()
            }
        } else {
            a.correlate = paths;
        }
        a.files.insert(0, "xprep".into());
        a.normalize()?;
        let r = crate::xprep::run(&a.files[0], &a)?;
        let mut r = Document::new(vec![r]).reports.remove(0);
        let name = self.doc.reports[i]
            .info
            .get("workspace_label")
            .cloned()
            .unwrap_or_else(|| files::base_name(&a.files[0]));
        let operation = if merge { "Merged" } else { "Compared" };
        r.info("workspace_label", format!("{operation} · {name}"));
        self.active = self.sources.len();
        self.sources.push(a);
        self.doc.reports.push(r);
        self.rack.marked.clear();
        self.switch(4)?;
        let table = if merge {
            "scales"
        } else {
            "dataset_correlations"
        };
        if self
            .current()
            .is_some_and(|r| r.data.get(table).is_some_and(Value::is_array))
        {
            self.table = Some(table.into());
            self.refresh()?;
        }
        self.status = format!(
            "{operation}   {} datasets     9  datasets     p  write from datasets",
            selected.len()
        );
        Ok(())
    }
}
