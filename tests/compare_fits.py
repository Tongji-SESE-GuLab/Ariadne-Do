"""Check a work-only Patterson solution and family-level paired inference."""
import csv
import json
import math
from pathlib import Path
from subprocess import run
import sys
import tempfile
import shutil

exe=Path(sys.argv[1]).resolve()
base=Path(__file__).resolve().parents[1]/"examples"

def invoke(*args, fail=False, workflow=False):
    p=run([exe,*args,*([] if "-o" in args else ["--json"]),"--fail-on","none"],capture_output=True)
    if fail:
        assert p.returncode==2,(args,p.stdout[:360],p.stderr[:400])
        return
    assert p.returncode==0,(args,p.stdout[-700:],p.stderr[:400])
    if "-o" in args:return
    doc=json.loads(p.stdout)
    return doc if workflow else doc["reports"][0]["data"]

def load(p):
    return json.loads(p.read_text())

def read(p):
    return list(csv.DictReader((p/"observations.csv").open()))

with tempfile.TemporaryDirectory() as tmp:
    root=Path(tmp)/"比对 两个模型"
    shutil.copytree(base/"hklf4",root)
    experiment=invoke("workflow",root/"compare.json","--root",root,"--allow-write",workflow=True)
    first=root/"isotropic";second=root/"anisotropic"
    paired=invoke("compare-fits",second,"--reference",first,"--top","3")
    check=paired["decision"]
    assert check["status"]=="compared",check
    assert "audit" not in paired["paired_scores"]
    assert check["audit_groups_withheld"]==101
    assert len(paired["selection_families"])==3
    assert paired["paired_scores"]["work"]["groups"]==810
    assert check["trial"]["parameters"]>check["reference"]["parameters"]
    assert experiment["steps"][-1]["decision"]["selection"]==check["selection"]
    a,b=map(read,[second,first])
    delta=[float(u["z_sigma"])**2-float(v["z_sigma"])**2 for u,v in zip(a,b) if u["role"]=="selection"]
    info=check["selection"]
    assert info["groups"]==info["families"]==len(delta)==101
    assert abs(sum(delta)-info["delta_chi_squared"])<1e-5
    se=math.sqrt(sum((d-sum(delta)/101)**2 for d in delta)/(101*100))
    assert abs(info["family_cluster_se"]-se)<1e-6
    reveal=invoke("compare-fits",second,first,"--show-audit")
    assert reveal["decision"]["lower_selection_loss"]==check["lower_selection_loss"]
    assert reveal["paired_scores"]["audit"]["groups"]==101
    assert reveal["decision"]["selection"]==check["selection"]
    print(json.dumps({"dataset":"YZ2080","selection":info,"trial":"anisotropic","reference":"isotropic",
                      "lower_loss":check["lower_selection_loss"],"audit":reveal["paired_scores"]["audit"]}))
    changed=(root/"data.hkl").read_text().splitlines()
    for i,o in enumerate(a):
        if o["role"]!="work":
            changed[i]=changed[i][:12]+f"{float(o['Iobs'])*.6+99:8.1f}"+changed[i][20:]
    alternate=root/"altered.hkl"
    alternate.write_text("\n".join(changed)+"\n")
    other=root/"perturbed"
    d=invoke("solve",alternate,"--meta",root/"experiment.json","--phasing","patterson","--adp","anisotropic",
             "--holdout","0.1","--selection","0.1","--out-dir",other)["decision"]
    assert d["role_counts"]=={"work":810,"selection":101,"audit":101}
    for key in ["parameters","covariance","objective","scale"]:
        assert load(other/"result.json")[key]==load(second/"result.json")[key],key
    assert (other/"model.cif").read_bytes()==(second/"model.cif").read_bytes()
    assert (other/"difference.map").read_bytes()==(second/"difference.map").read_bytes()
    invoke("compare-fits",other,first,fail=True)
    invoke("compare-fits",first,first,"--top","0",fail=True)
    invoke("refine",root/"model.cif","--hkl",root/"data.hkl","--selection",".6","--holdout",".4","--out-dir",root/"invalid",fail=True)
    csvout=root/"all.csv"
    invoke("xprep",root/"data.hkl","--meta",root/"experiment.json","--selection",".1","--holdout",".1","--merge","-o",csvout)
    assert {o["role"] for o in csv.DictReader(csvout.open())}=={"work","selection","audit"}
    reread=invoke("inspect",root/"model.cif","--hkl",csvout)
    assert reread["partition"]["counts"]==d["role_counts"]
    invoke("xprep",root/"data.hkl","--meta",root/"experiment.json","--selection",".1","--merge","-o",root/"mix.mtz",fail=True)
    print("Perturbed 202 held-out totals: identical solution, covariance, objective, scale, map. Mismatch refused.")
    twins=base/"hklf5"
    common=("refine",twins/"model.cif","--hkl",twins/"overlap.hkl","--hklf","5","--same-phase",
            "--refine-fractions","--holdout","0.05","--selection","0.08")
    left=root/"twin-a";right=root/"twin-b"
    invoke(*common,"--out-dir",left)
    invoke(*common,"--joint-weights","reported","--out-dir",right)
    t=invoke("compare-fits",right,left)
    s=t["paired_scores"]["selection"]
    assert 0<s["families"]<s["groups"]
    assert t["decision"]["status"]=="compared"
    import statistics
    a=[r for r in read(right) if r["role"]=="selection"]
    b=[r for r in read(left) if r["role"]=="selection"]
    def r1(rows):
        obs=[math.sqrt(max(0.,float(r["Iobs"]))) for r in rows]
        return sum(abs(o-math.sqrt(float(r["Icalc"]))) for o,r in zip(obs,rows))/sum(obs)
    for label,rows in [("trial",a),("reference",b)]:
        assert abs(s["intensity"][label+"_R1"]-r1(rows))<2e-12
        assert abs(s["intensity"][label+"_median_abs_z"]-statistics.median(abs(float(r["z_sigma"]))for r in rows))<2e-8
    print("HKLF5 matched totals",s["groups"],"independent families",s["families"],"changed weights",s["delta_chi_squared"])
    rows=(right/"observations.csv").read_text().splitlines()
    (right/"observations.csv").write_text("\n".join(rows[:-1])+"\n")
    invoke("compare-fits",right,left,fail=True)
