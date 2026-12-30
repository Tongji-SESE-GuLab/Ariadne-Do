"""Replay the same scientific inputs in another directory. Destroy old fit outputs first."""
from pathlib import Path
import json, shutil, subprocess, sys, tempfile
import numpy as np
exe=Path(sys.argv[1]).resolve()
base=Path(__file__).resolve().parents[1]/"examples"
backend=sys.argv[2] if len(sys.argv)>2 else "cpu"
def invoke(*args,fail=False):
    p=subprocess.run([exe,*args,"--json","--fail-on","none"],capture_output=True)
    if fail:
        assert p.returncode==2,p.stdout[:360]
        return
    assert not p.returncode,(args,p.stdout[:700],p.stderr[:500])
    return json.loads(p.stdout)["reports"][0]["data"]
def load(p):return json.loads(p.read_text())
def verify(root,overlap):
    case=base/("hklf5" if overlap else "hklf4")
    original=root/"original"
    controls=["--hkl",case/"overlap.hkl","--hklf","5","--same-phase","--strategy","multistart","--joint-weights","reported"] if overlap else [
        "--hkl",case/"data.hkl","--holdout","0.1","--seed","1729","--joint-weights","0.1175,0.3892","--weight-units","absolute","--weight-cycles","3","--hydrogen","auto"]
    a=invoke("refine",case/"model.cif",*controls,"--backend",backend,"--out-dir",original)
    assert a["decision"]["converged"],a["decision"]
    files=["request.json","replay.json","observations.csv","model.cif"]
    inputs=root/"重播"
    inputs.mkdir()
    for file in files:shutil.copyfile(original/file,inputs/file)
    csv=inputs/"observations.csv"
    lines=csv.read_text().splitlines()
    for i in range(1,len(lines)):
        fields=lines[i].split(",")
        for j in (8,9,13):fields[j]="unavailable"
        lines[i]=",".join(fields)
    csv.write_text("\n".join(lines)+"\n")
    replay=inputs/"replay.json"
    assert "decision" in invoke("inspect",replay)
    new=root/"fresh"
    b=invoke("run",replay,"--out-dir",new,"--backend",backend)
    assert b["decision"]["converged"]
    assert a["decision"]["role_counts"]==b["decision"]["role_counts"]
    aa,bb=[load(p/"result.json") for p in [original,new]]
    assert aa["parameter_names"]==bb["parameter_names"]
    for k in ["parameters","covariance","objective","initial_objective","scale","active_mask"]:
        np.testing.assert_allclose(aa[k],bb[k],rtol=1e-11,atol=1e-14,err_msg=k)
    assert aa["weighting"]["cycles"]==bb["weighting"]["cycles"]
    assert aa["weighting"]["units"]==bb["weighting"]["units"]
    assert aa["performance"]["selected_start"]==bb["performance"]["selected_start"]
    assert (new/"observations.csv").read_text()==(original/"observations.csv").read_text()
    if overlap:assert b["decision"]["converged_starts"]==5 and abs(b["decision"]["R1_gt"]-.057464)<1e-5
    else:assert b["decision"]["role_counts"]["audit"]==101 and (new/"difference.map").is_file()
    print(backend,case.name,"N=",bb["n_parameters"],"R1_gt=",b["decision"]["R1_gt"],
          "same objective, covariance, predictions, weights and selected start")
    bad=load(replay);bad["weights"]["cycles"]=0;replay.write_text(json.dumps(bad))
    invoke("run",replay,"--out-dir",root/"reject",fail=True)
    assert not (root/"reject").exists()
for overlap in [False,True]:
    with tempfile.TemporaryDirectory() as td:verify(Path(td),overlap)
with tempfile.TemporaryDirectory() as td:
    root=Path(td)
    case=base/"hklf4"
    job=root/"prepare"
    invoke("prepare",case/"data.hkl","--meta",case/"experiment.json","--out-dir",job)
    req=load(job/"request.json")
    assert set(req["cell"])=={"a","b","c","alpha","beta","gamma"}
    assert len(req["elements"])==28
    sol=invoke("run",job/"request.json","--wavelength","1.54184","--out-dir",root/"solution","--backend",backend)
    assert sol["decision"]["converged"] and sol["decision"]["R1_gt"]<.1
    info=invoke("run",root/"solution"/"request.json","--out-dir",root/"refinement","--backend",backend)
    assert info["decision"]["converged"] and info["decision"]["R1_gt"]<.1
    print("AriadneXL autosolve + refine",sol["decision"]["R1_gt"],info["decision"]["R1_gt"])
