//! Deterministic triage of existing observations. The alert list remains
//! authoritative. Each group addresses one physical or documentary question.
//! The ordinal references below are one-based, JSON/MCP offsets zero-based.
use crate::report::{Finding, Report};
use serde_json::{Value, json};
use std::collections::BTreeMap;

pub(crate) fn family(f: &Finding) -> &str {
    let code = f.code.as_str();
    if let Some(n) = code
        .strip_prefix("PLAT")
        .and_then(|v| v.parse::<u32>().ok())
    {
        return match n {
            230..=232 => "rigid_bond",
            201..=203 | 210..=229 | 233..=245 | 250 | 260 => "adp",
            110..=116 | 119..=129 => "symmetry",
            130..=140 | 159 => "cell_metric",
            141..=158 | 181 | 182 => "cell_precision",
            74..=76 => "occupancy",
            80 | 81 | 86 | 87 | 937 => "refinement_statistics",
            107..=109 | 610 | 813 | 816 => "twin_model",
            161..=163 | 166 | 798 | 799 => "site_precision",
            167 | 169 | 172..=179 | 186..=192 | 194 | 195 => "refinement_restraints",
            609 | 823 | 824 | 869 => "solvent_model",
            410..=417 | 420 | 430..=434 | 777 | 778 => "hydrogen_contact",
            804 => "packing_encoding",
            601 | 605 | 606 => "voids",
            780..=782 | 791..=793 | 916 => "absolute_structure",
            51..=67 => "absorption",
            480..=484 | 701..=758 | 762 | 770..=776 | 779 => "geometry_table",
            901 | 906 | 911..=915 => "reflection_coverage",
            934 | 935 | 936 => "reflection_outlier",
            971..=978 => "residual_density",
            43 | 44 | 45 | 46 | 48 | 49 | 68 => "composition",
            _ => code,
        };
    }
    if code.starts_with("STRVA") || code.starts_with("STRDE") {
        "absolute_structure"
    } else if code.starts_with("ABST") {
        "absorption"
    } else if code.starts_with("ADP.") {
        "adp"
    } else if code.starts_with("CHEM") || code.starts_with("CELLZ") {
        "composition"
    } else if code.starts_with("SYM") {
        "symmetry"
    } else if code.starts_with("REFL") || code.starts_with("THET") {
        "reflection_coverage"
    } else if code.starts_with("PUBL") {
        "publication"
    } else {
        code
    }
}

pub(crate) fn guide(kind: &str) -> (&'static str, &'static str) {
    match kind {
        "cell_metric" => (
            "晶胞与空间群约束",
            "核对定向矩阵、轴设置和空间群操作。区分六方轴与菱方轴，重选晶胞时同步变换坐标、位移张量和反射指数。",
        ),
        "occupancy" => (
            "占位率与特殊位置",
            "按位点重数和占位率核算晶胞组成。核对原始占位因子、无序组和自由变量，再判断是否存在真实缺位。",
        ),
        "refinement_statistics" => (
            "精修收敛与权重",
            "核对最终周期的最大位移与标准不确定度之比、拟合优度、权重和强度误差。按分辨率检查残差。",
        ),
        "site_precision" => (
            "坐标与标准不确定度",
            "对照精修输出和原子标签，检查固定坐标、特殊位置、原点选择及导出时的数值精度。",
        ),
        "refinement_restraints" => (
            "精修约束与限制",
            "核对指令、作用原子和标准不确定度，结合局部几何、差值图和实验记录说明采用依据。",
        ),
        "twin_model" => (
            "晶畴关系与反射输入",
            "用空间群的倒易操作核对双晶律，检查 HKLF 类型、重叠分组、强度标准差和晶畴分数的可辨识性。",
        ),
        "solvent_model" => (
            "溶剂散射贡献",
            "核对掩膜、FAB 文件与 ABIN 所指的自由变量，检查附加散射的尺度和位移参数。",
        ),
        "packing_encoding" => (
            "堆积对称码",
            "检查对称操作链和未折叠平移。对超出单数字范围的镜像，按完整平移重新求距离。",
        ),
        "absolute_structure" => (
            "绝对结构与反演孪晶",
            "对照 Friedel 对覆盖、Flack 参数及其标准不确定度，检查反演孪晶与消光。",
        ),
        "voids" => (
            "孔隙与溶剂",
            "按探针半径和网格间距复核体积，结合差值密度、占位与化学式判断孔内客体。",
        ),
        "absorption" => (
            "吸收与透射率",
            "核对晶体尺寸、线吸收系数、校正方法及 Tmin/Tmax，保留仪器给出的传输因子。",
        ),
        "rigid_bond" => (
            "刚性键位移差",
            "核对沿键方向的位移差、投影标准不确定度与残差尺度，再检查涉及多个异常键的原子。",
        ),
        "adp" => (
            "原子位移参数",
            "核对位移张量的主轴、占位、局部无序及对称性约束。",
        ),
        "cell_precision" => (
            "晶胞参数精度",
            "将晶胞参数及标准不确定度与定向矩阵和晶胞精修记录核对。",
        ),
        "symmetry" => (
            "空间群与对称性",
            "核对操作、原点、消光和等价反射的一致性，再评估候选空间群。",
        ),
        "hydrogen_contact" => (
            "氢原子与短接触",
            "核对供体、受体的对称像、共享质子和互斥无序组。",
        ),
        "geometry_table" => (
            "几何表与坐标",
            "核对原始行号、对称码以及坐标反算的距离和角度。",
        ),
        "reflection_coverage" => (
            "反射覆盖",
            "核对分辨率范围、系统消光、Friedel 对及测量和精修的反射计数。",
        ),
        "reflection_outlier" => (
            "反射残差",
            "按指数回查观测强度、预测总强度与 σ，保留重叠组和原始记录。",
        ),
        "residual_density" => ("残余电子密度", "对照差值图峰谷、附近原子、吸收和无序模型。"),
        "composition" => (
            "化学式与晶胞组成",
            "用占位、特殊位置重数与 Z 重算晶胞组成，核对结构式和溶剂。",
        ),
        "publication" => ("出版信息", "按原始报告逐项核对出版信息与出处。"),
        _ => (
            "逐项复核",
            "对照原始条目、测量记录及该编号的 checkCIF 说明。",
        ),
    }
}

fn atoms(f: &Finding) -> Vec<String> {
    let mut labels = Vec::new();
    for a in [
        &f.evidence["a"]["atom"],
        &f.evidence["b"]["atom"],
        &f.evidence["atom"],
    ] {
        if let Some(v) = a.as_str() {
            labels.push(v.to_owned())
        }
    }
    if let Some(ls) = f.evidence["labels"].as_array() {
        labels.extend(ls.iter().filter_map(Value::as_str).map(str::to_owned));
    }
    labels.sort_unstable();
    labels.dedup();
    labels
}

fn work_residuals(r: &Report) -> Option<Value> {
    let v = r.data.get("diagnostics")?;
    let work = v["by_role"]
        .as_array()?
        .iter()
        .find(|x| x["role"] == "work")?;
    let rms = work["rms_z"].as_f64()?;
    let mad = work["mad_sigma"].as_f64()?;
    let n = work["n"].as_u64()?;
    let flag = if n < 30 {
        "few_observations"
    } else if mad > 2. {
        "broad"
    } else if rms > 2. && rms > 2. * mad {
        "tails"
    } else if rms > 2. {
        "large_rms"
    } else if rms < 0.5 {
        "small_rms"
    } else {
        "within_screen"
    };
    Some(
        json!({"role":"work","n":n,"rms_z":rms,"mad_sigma":mad,"median_z":work["median_z"],
        "abs_z_ge_5":work["abs_z_ge_5"],"worst_group":work["worst_group"],"worst_hkl":work["worst_hkl"],
        "screen":flag,"definition":"z=(Iobs-Icalc)/sigma(Iobs), MAD scaled by 1.4826. Screen at RMS outside 0.5 to 2 or scaled MAD above 2 for n >= 30."}),
    )
}

fn by_frequency(counts: BTreeMap<String, usize>) -> Value {
    let mut data: Vec<_> = counts.into_iter().collect();
    data.sort_by_key(|(_, n)| std::cmp::Reverse(*n));
    Value::Array(
        data.into_iter()
            .take(6)
            .map(|(atom, count)| json!({"atom":atom,"occurrences":count}))
            .collect(),
    )
}

pub fn annotate(r: &mut Report) {
    let residuals = work_residuals(r);
    let mut clusters = BTreeMap::<&str, Vec<usize>>::new();
    for (i, f) in r.findings.iter().enumerate() {
        clusters.entry(family(f)).or_default().push(i);
    }
    let mut groups = Vec::new();
    for (key, mut indices) in clusters {
        let (title, guide) = guide(key);
        let mut levels = BTreeMap::new();
        let mut codes = BTreeMap::new();
        let mut sites = BTreeMap::new();
        // Prioritize severity, then normalized magnitude *only* for the
        // identical rigid-bond statistic. Preserve input order on ties.
        indices.sort_by(|&a, &b| {
            let fa = &r.findings[a];
            let fb = &r.findings[b];
            fa.level.cmp(&fb.level).then_with(|| {
                if key == "rigid_bond" {
                    let z = |f: &Finding| {
                        f.quantity
                            .as_ref()
                            .filter(|q| q.metric == "rigid_bond_z")
                            .map_or(0., |q| q.value.abs())
                    };
                    z(fb).total_cmp(&z(fa))
                } else {
                    a.cmp(&b)
                }
            })
        });
        for &i in &indices {
            let f = &r.findings[i];
            *levels.entry(f.level).or_insert(0usize) += 1;
            *codes.entry(f.code.as_str()).or_insert(0usize) += 1;
            for s in atoms(f) {
                *sites.entry(s).or_insert(0) += 1;
            }
        }
        let first = indices[0];
        let f = &r.findings[first];
        let mut row = json!({"family":key,"title":title,"level":f.level,"count":indices.len(),"levels":levels,"codes":codes,
            "inspect":guide,"site_count":sites.len(),"frequent_sites":by_frequency(sites),
            "example":{"ordinal":first+1,"code":f.code,"object":f.object,"quantity":f.quantity,"line":f.line,
                       "source":f.source,"section":"findings","offset":first,"limit":1},
            "ordinals":indices.into_iter().map(|i|i+1).collect::<Vec<_>>()});
        if key == "rigid_bond"
            && let Some(stat) = &residuals
        {
            row["residual_screen"] = stat["screen"].clone();
            if stat["screen"] == "broad" {
                row["inspect"] = json!(
                    "工作集标准化残差整体偏宽。先核对积分 σ、强度尺度和权重，再按沿键位移差及其不确定度排查局部无序。"
                )
            }
        }
        if key == "geometry_table"
            && let Some(rows) = r.data.get("symmetry_code_review").and_then(Value::as_array)
        {
            let mut status = BTreeMap::new();
            for item in rows {
                if let Some(k) = item["status"].as_str() {
                    *status.entry(k).or_insert(0usize) += 1;
                }
            }
            row["symmetry_code_review"] = json!(status);
        }
        groups.push(row);
    }
    groups.sort_by_key(|g| {
        (
            g["level"]
                .as_str()
                .and_then(|s| s.chars().next())
                .unwrap_or('Z'),
            std::cmp::Reverse(g["count"].as_u64()),
            g["example"]["ordinal"].as_u64(),
        )
    });
    let high = r
        .findings
        .iter()
        .filter(|f| matches!(f.level, 'A' | 'B'))
        .count();
    let unmatched = r
        .data
        .get("comparison")
        .and_then(|c| c["entries"].as_array())
        .map(|rows| rows.iter().filter(|e| e["review"] == true).count());
    let nlocal = r
        .data
        .get("ariadne_diagnostics")
        .and_then(Value::as_array)
        .map_or(0, Vec::len);
    let inspect = high > 0
        || unmatched.is_some_and(|n| n > 0)
        || nlocal > 0
        || r.data
            .get("decision")
            .is_some_and(|d| d["review"] == "inspect")
        || residuals.as_ref().is_some_and(|v| {
            matches!(
                v["screen"].as_str(),
                Some("broad" | "tails" | "large_rms" | "small_rms")
            )
        });
    let status = if r.error {
        "error"
    } else if inspect {
        "inspect"
    } else if r.findings.is_empty() {
        "no_alerts"
    } else {
        "advisory"
    };
    let mut brief = json!({"schema":"ariadne.review/1","status":status,
        "engine":r.info.get("engine"),"alerts":r.findings.len(),"high_priority":high,
        "ariadne_diagnostics":nlocal,"reference_differences":unmatched,"groups":groups.len(),
        "index":"review_groups","ordinal_base":1,"offset_base":0});
    if let Some(stat) = residuals {
        brief["work_residuals"] = stat;
    }
    if let Some(g) = groups.first() {
        brief["first"] = json!({"family":g["family"],"title":g["title"],"level":g["level"],"count":g["count"],
            "inspect":g["inspect"],"example":g["example"]});
    }
    r.put("triage", brief);
    r.data
        .insert("review_groups".to_owned(), Value::Array(groups));
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn stable_priorities_and_work_only() {
        let mut r = Report::new("x", "", "rust");
        r.plat(430, 'C', "hydrogen");
        r.plat(231, 'B', "C1 C2 4.2 s.u.");
        r.plat(230, 'B', "C1 C3 8.6 s.u.");
        r.findings[1].evidence = json!({"a":{"atom":"C1"},"b":{"atom":"C2"}});
        r.findings[2].evidence = json!({"a":{"atom":"C1"},"b":{"atom":"C3"}});
        r.put(
            "diagnostics",
            json!({"by_role":[{"role":"audit","n":500,"rms_z":200.,"mad_sigma":98.},
            {"role":"work","n":80,"rms_z":1.5,"mad_sigma":1.}]}),
        );
        r.finish();
        annotate(&mut r);
        assert_eq!(
            r.data["triage"]["work_residuals"]["screen"],
            "within_screen"
        );
        assert_eq!(r.data["triage"]["high_priority"], 2);
        assert_eq!(
            r.data["review_groups"][0]["frequent_sites"][0]["atom"],
            "C1"
        );
        assert_eq!(r.data["review_groups"][0]["count"], 2);
        assert_eq!(r.data["review_groups"][0]["example"]["ordinal"], 2);
        assert_eq!(r.findings[0].code, "PLAT231");
    }
}
