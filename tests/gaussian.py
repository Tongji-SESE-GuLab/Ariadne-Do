"""AriadneXL 0.8 independent analytic fit, cross-role counterfactual and path tests."""
import copy
import json
import sys
from itertools import product
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import numpy as np
from ariadne_xtal import Structure, __version__
from ariadne_xtal.scattering import calculated_intensities
from ariadne_xtal.joint_refinement import refine_observations

exe=Path(sys.argv[1]).resolve()
backend=sys.argv[2] if len(sys.argv)>2 else "cpu"
def invoke(*args,error=False):
    p=run([exe,*args,"--json","--fail-on","none"],capture_output=True,text=True)
    if error:
        assert p.returncode==2,(p.returncode,args,p.stdout[:300])
        return p.stdout+p.stderr
    assert not p.returncode,(args,p.stderr,p.stdout[:800])
    return json.loads(p.stdout)["reports"][0]["data"]

def save(p,v):
    p.write_text(json.dumps(v,allow_nan=False))

def experiment():
    rng=np.random.default_rng(54109)
    cell=dict(a=10.,b=9.,c=11.,alpha=90.,beta=91.,gamma=90.)
    atoms=[dict(label=e+str(i+1),element=e,frac=xyz,u_iso=.032+.003*i,
                refine_xyz=i==1,refine_u=i>0,f_prime=-.25,f_double_prime=.15*(i+1))
           for i,(e,xyz) in enumerate(zip(["Cu","Cl","N"],[[.113,.265,.51],[.276,.354,.659],[.078,.41,.4003]]))]
    structure=dict(schema_version=1,cell=cell,atoms=atoms,wavelength=.71073,spacegroup="P 1")
    hkl=np.array([h for h in product(range(1,6),range(-5,6),range(-5,6))],int)
    rng.shuffle(hkl)
    all_i=calculated_intensities(Structure.from_dict(structure),hkl,scale=1.32)
    groups=[]
    for i in range(151):
        part=slice(3*i,3*i+3)
        c=rng.uniform(.65,1.32,3)
        if i%19==0:c[2]=0.
        d=np.array([0,1,i%2])
        r=rng.normal(size=(0 if i%23==0 else i%3+1,3))*.043
        z=r@(all_i[part]*c*np.array([.691,.309])[d])+rng.normal(size=len(r))
        groups.append(dict(label=f"spot-{i}",role="work" if i<112 else "selection" if i<132 else "audit",
                         hkl=hkl[part].tolist(),R=r.tolist(),z=z.tolist(),coefficients=c.tolist(),domain_ids=d.tolist(),
                         residual_constant=float(rng.chisquare(9)),valid_pixels=11+len(z),background_rank=2))
    atoms[1]["frac"]=[.2768,.3532,.6595]
    atoms[2]["u_iso"]=.046
    request=dict(id="calibrated",action="joint-refine",structure="model.json",observations="观测.json",
                 phase_relation="same_phase_supported",domain_fractions=[.58,.42],refine_domain_fractions=True,
                 options=dict(ftol=1e-12,xtol=1e-12,gtol=1e-10))
    return structure,groups,request

with TemporaryDirectory() as tmp:
    root=Path(tmp)
    base=root/"输入"
    base.mkdir()
    req=base/"request.json"
    structure,groups,request=experiment()
    save(req,request);save(base/"model.json",structure);save(base/"观测.json",{"groups":groups})
    expected=refine_observations(Structure.from_dict(structure),groups,**{k:request[k] for k in
                ("phase_relation","domain_fractions","refine_domain_fractions","options")})
    pre=invoke("inspect",req)
    assert pre["decision"]["status"]=="ready" and pre["gaussian_observations"]["modes"]==sum(len(g["z"]) for g in groups)
    def fit(folder):
        out=root/folder
        r=invoke("run",req,"--out-dir",out,"--backend",backend)
        assert r["decision"]["converged"] and r["decision"]["R1_work"] is None
        assert not any((out/f).exists() for f in ("data.hkl","refined.fcf","observations.csv","difference.map"))
        cif=(out/"analysis.cif").read_text().lower()
        assert "_refine_ls_r_factor_all" not in cif and "_ariadne_work_modes" in cif
        return json.loads((out/"result.json").read_text())
    got=fit("fit")
    assert got["parameter_names"]==expected["parameter_names"]
    assert got["jacobian_rank"]==got["n_parameters"]==expected["n_parameters"]
    for name in ("objective","initial_objective","scale","domain_fractions","domain_fraction_standard_uncertainties","parameters"):
        np.testing.assert_allclose(got[name],expected[name],rtol=1e-7,atol=3e-9,err_msg=name)
    np.testing.assert_allclose(got["covariance"],expected["covariance"],rtol=5e-6,atol=2e-13)
    for k in ("work","selection","audit"):
        assert got["scores"][k]["groups"]==expected["scores"][k]["groups"]
        assert got["scores"][k]["compressed_modes"]==expected["scores"][k]["compressed_modes"]
        np.testing.assert_allclose(got["scores"][k]["chi_squared"],expected["scores"][k]["chi_squared"],rtol=5e-8)
    assert len(got["groups"])==len(groups)
    for g,t in zip(got["groups"],expected["groups"]):
        for name in ("label","role","n_components","n_modes"):
            assert g[name]==t[name]
        np.testing.assert_allclose(g["predicted_components"],t["predicted_components"],rtol=3e-7,atol=1e-8)
    assert invoke("evidence",root/"fit","--topic","modes","--group","1")["modes"][0]["predicted_modes"]==[]
    for i in (79,135):
        q=invoke("evidence",root/"fit","--topic","modes","--reflection",",".join(map(str,groups[i]["hkl"][0])))["modes"][0]
        assert q["label"]==groups[i]["label"]
        np.testing.assert_allclose(q["predicted_modes"],np.asarray(q["R"])@q["predicted_components"],atol=1e-11)
    fixed=dict(request,refine_domain_fractions=False)
    save(req,fixed)
    control=fit("fixed")
    compared=invoke("compare-fits",root/"fit","--reference",root/"fixed")
    selection=compared["paired_scores"]["selection"]
    assert selection["groups"]==20 and "audit" not in compared["paired_scores"]
    np.testing.assert_allclose(selection["delta_chi_squared"],got["scores"]["selection"]["chi_squared"]-control["scores"]["selection"]["chi_squared"],atol=1e-8)
    save(req,request)
    alt=copy.deepcopy(groups)
    for g in alt[112:]:
        g["z"]=[x+500. for x in g["z"]];g["residual_constant"]+=35.
    save(base/"观测.json",alt)
    again=fit("counterfactual")
    invoke("compare-fits",root/"fit",root/"counterfactual",error=True)
    for k in ("parameters","covariance","domain_fractions","initial_objective","objective"):
        np.testing.assert_allclose(got[k],again[k],rtol=1e-12,atol=1e-15)
    for k in ("selection","audit"):
        assert again["scores"][k]["chi_squared"]>1e6
    for name,fields in (("role",dict(role="test")),("negative",dict(coefficients=[-1.,0.,1.])),
                        ("pixels",dict(valid_pixels=1)),("shape",dict(R=[[1.]])),
                        ("leak",dict(hkl=[[-v for v in h] for h in alt[0]["hkl"]]))):
        bad=copy.deepcopy(groups)
        bad[-1].update(fields)
        save(base/"观测.json",bad)
        out=root/name
        err=invoke("run",req,"--out-dir",out,error=True)
        assert not out.exists() and (name!="leak" or "crosses roles" in err)
    outside=root/"secret.json"
    save(outside,structure)
    (base/"link").symlink_to(outside)
    for path in ("../secret.json",str(outside),"link"):
        save(req,dict(request,structure=path))
        invoke("inspect",req,error=True)
    save(req,dict(action="legacy",engine="shelxl",input="model.json"))
    invoke("run",req,"--out-dir",root/"deny",error=True)
    print(json.dumps(dict(ariadnexl=__version__,backend=backend,groups=len(groups),modes=pre["gaussian_observations"]["modes"],
                     rank=got["jacobian_rank"],fractions=got["domain_fractions"],scores=got["scores"],
                     max_abs_parameter_error=float(np.max(abs(np.subtract(got["parameters"],expected["parameters"])))),
                     max_abs_covariance_error=float(np.max(abs(np.subtract(got["covariance"],expected["covariance"])))),
                     objective=got["objective"],objective_error=got["objective"]-expected["objective"],
                     changed_nonworking_data_fit_unchanged=True),indent=2))
