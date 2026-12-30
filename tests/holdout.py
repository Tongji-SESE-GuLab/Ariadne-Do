"""Perturb only test intensities and check that fitting and maps do not change."""
from pathlib import Path
import csv, sys, tempfile, subprocess, json
import gemmi
import numpy as np
import refinement

exe = Path(sys.argv[1]).resolve()
case = Path(__file__).resolve().parents[1] / "examples" / "hklf4"
backend = sys.argv[2] if len(sys.argv)>2 else "cpu"

def run(path, name, *extra):
    dest = path/name
    cmd=[exe,*extra,"--backend",backend,"--joint-weights","0.1175,0.3892","--weight-units","absolute",
         "--weight-cycles","3","--out-dir",dest,"--json","--fail-on","none"]
    p=subprocess.run(cmd,capture_output=True)
    assert p.returncode==0, (p.stderr[:500],p.stdout[:900])
    rep=json.loads(p.stdout)["reports"][0]
    assert not rep["error"],rep.get("findings",[])[:1]
    d=rep["data"]["decision"]
    assert d["parameters"]==d["rank"]==64 and d["converged"],d
    refinement.verify(dest)
    return d

def same_fit(a,b):
    for name in ("model.cif","refined.cif","data.hkl","covariance.json","weighting.json","difference.map"):
        if name=="difference.map":
            x,y=[gemmi.read_ccp4_map(str(p/name)).grid for p in (a,b)]
            np.testing.assert_array_equal(np.array(x),np.array(y))
        else:
            assert (a/name).read_bytes()==(b/name).read_bytes(), name
    p,q=[json.loads((k/"result.json").read_text()) for k in (a,b)]
    assert p["parameters"]==q["parameters"] and p["objective"]==q["objective"]
    assert p["scores"]["work"]==q["scores"]["work"]
    assert p["scores"]["audit"]["chi_squared"]!=q["scores"]["audit"]["chi_squared"]
    assert p["scores"]["audit"]["groups"]>0

with tempfile.TemporaryDirectory() as tmp:
    path=Path(tmp)
    args=["--meta",case/"experiment.json","--holdout","0.10","--seed","1729","--phasing","patterson"]
    a=run(path,"solve","solve",case/"data.hkl",*args)
    rec=list(csv.DictReader((path/"solve"/"observations.csv").open()))
    assert a["role_counts"]=={"work":911,"audit":101}
    assert a["R1_free"]<.09 and a["R1_work"]<.09
    lines=(case/"data.hkl").read_text().splitlines()
    assert len(lines)==len(rec)+1
    for i,r in enumerate(rec):
        if r["role"]=="audit":
            lines[i]=lines[i][:12]+f"{float(r['Iobs'])*2+73:8.1f}"+lines[i][20:]
    altered=path/"altered.hkl"
    altered.write_text("\n".join(lines)+"\n")
    b=run(path,"altered","solve",altered,*args)
    assert b["R1_free"]>.20 and a["R1_work"]==b["R1_work"]
    same_fit(path/"solve",path/"altered")
    print("Held-out intensity change",a["R1_free"],b["R1_free"],"unchanged Rwork",a["R1_work"])
    # Source statuses instead of newly sampling a partition. Mark one extra row excluded.
    f=gemmi.cif.read_file(str(path/"solve"/"refined.fcf"))
    bl=f.sole_block()
    status=bl.find_values("_refln_observed_status")
    masked=next(i for i,x in enumerate(status) if x!="f")
    status[masked]="x"
    f.write_file(str(path/"a.fcf"))
    measured=bl.find_values("_refln_F_squared_meas")
    for i,v in enumerate(status):
        if v in ("f","x"): measured[i]=str(float(measured[i])+450)
    f.write_file(str(path/"b.fcf"))
    for k in ("a","b"):
        d=run(path,k,"refine",case/"model.cif","--fcf",path/(k+".fcf"))
        assert d["role_counts"]=={"work":910,"audit":101,"excluded":1}
        assert list(gemmi.cif.read_file(str(path/k/"refined.fcf")).sole_block().find_values("_refln_observed_status"))[masked]=="x"
    same_fit(path/"a",path/"b")
    print("Source f and x flags preserved, fit and map unchanged.")
