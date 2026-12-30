"""Verify public Python interchange, with AriadneXL 0.8 installed in this environment."""
import json, sys, tempfile, subprocess
from pathlib import Path
import numpy as np
from ariadne_xtal import __version__
from ariadne_xtal.model import Reflections, Structure

exe=Path(sys.argv[1]).resolve()
case=Path(__file__).resolve().parents[1]/"examples"/"hklf4"
def invoke(*args, error=False):
    p=subprocess.run([exe,*args,"--fail-on","none"],capture_output=True,text=True)
    if error:
        assert p.returncode!=0,(p.returncode,p.stdout[:300])
    else:
        assert p.returncode==0,(args,p.stdout[:500],p.stderr[:500])
    return p.stdout

with tempfile.TemporaryDirectory() as td:
    root=Path(td)
    m=root/"模型.json"
    d=root/"intensities.json"
    invoke("convert",case/"model.cif","-o",m)
    invoke("xprep",case/"data.hkl","--meta",case/"experiment.json","--format","ariadnexl","-o",d)
    structure=Structure.from_dict(json.loads(m.read_text()))
    obs=Reflections.from_dict(json.loads(d.read_text()))
    assert len(obs)==1012 and len(structure.atoms)==7
    assert all(x.u_aniso is not None for x in structure.atoms)
    x=root/"roundtrip.json"
    x.write_text(json.dumps(structure.to_dict()))
    flags=np.arange(len(obs))%14==3
    refl=Reflections(obs.hkl,obs.intensity,obs.sigma,batch=np.arange(len(obs))%5+1,free_flags=flags)
    y=root/"roundtrip_refl.json"
    y.write_text(json.dumps(refl.to_dict()))
    restored=Structure.from_dict(json.loads(invoke("convert",x,"--format","ariadnexl")))
    for a,b in zip(restored.atoms,structure.atoms):
        assert a.label==b.label
        np.testing.assert_allclose(a.u_aniso,b.u_aniso,atol=2e-14,rtol=1e-13)
        np.testing.assert_allclose(a.frac,b.frac,atol=2e-14,rtol=1e-13)
    back=Reflections.from_dict(json.loads(invoke("xprep",y,"--meta",x,"--format","ariadnexl")))
    np.testing.assert_array_equal(back.batch,refl.batch)
    np.testing.assert_array_equal(back.free_flags,refl.free_flags)
    np.testing.assert_array_equal(back.hkl,refl.hkl)
    np.testing.assert_allclose(back.intensity,refl.intensity,rtol=1.e-14)
    np.testing.assert_allclose(back.sigma,refl.sigma,rtol=1.e-14)
    out=root/"native"
    r=json.loads(invoke("refine",x,"--hkl",y,"--out-dir",out,"--json","--backend","cpu"))["reports"][0]
    a=r["data"]["decision"]
    assert a["converged"] and a["rank"]==64 and a["role_counts"]["audit"]==int(flags.sum())
    assert a["domain_fractions"] is None and not r["error"]
    for j in ["model.json","refined.json"]:
        s=Structure.from_dict(json.loads((out/j).read_text()))
        assert len(s.atoms)==7
    print("AriadneXL",__version__,"structure and reflection roundtrip",len(obs),a["role_counts"],a["R1_work"],a["R1_free"])
    bad=structure.to_dict()
    bad["atoms"][0]["u_aniso"][0][2]+=1.
    z=root/"invalid.json"
    z.write_text(json.dumps(bad))
    invoke("check",z,error=True)
    data=refl.to_dict()
    data["free_flags"][0]=2
    z.write_text(json.dumps(data))
    invoke("refine",x,"--hkl",z,"--out-dir",root/"bad",error=True)
    assert not (root/"bad").exists()
