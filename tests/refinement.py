"""Independently check native reports against the numerical outputs in a job."""
import csv
import json
import itertools
from pathlib import Path
import sys
import gemmi as g
import numpy as np

def verify(p):
    fit=json.loads((p/"result.json").read_text())
    if "refinement" in fit:fit=fit["refinement"]
    job=json.loads((p/"manifest.json").read_text())
    report=json.loads((p/"validation"/"report.json").read_text())["reports"][0]
    assert not report["error"] and ".ariadne-" not in json.dumps(report)
    assert (p/"validation"/"reply.cif").is_file()
    assert (p/"validation"/"report.html").is_file()
    for name in ("analysis.cif","refined.cif","validation/reply.cif"):
        g.cif.read_file(str(p/name))
    rec=list(csv.DictReader((p/"observations.csv").open()))
    observed=np.array([float(x["Iobs"]) for x in rec])
    sigma=np.array([float(x["sigma"]) for x in rec])
    calc=np.array([float(x["Icalc"]) for x in rec])
    results=report["data"]["recomputed_intensity_residuals"]
    assert sum(len(r["contributions"].split("|")) for r in rec)==job["rows"]
    working=np.array([row["role"]=="work" for row in rec])
    for mask,name in [(working,"all"),(working & (observed>2*sigma),"gt")]:
        fo=np.maximum(observed[mask],0)**.5
        fc=calc[mask]**.5
        index=np.sum(abs(fo-fc))/np.sum(fo)
        np.testing.assert_allclose(results["R1_"+name],index,atol=1e-8)
        if "metrics" in fit and not any(x["role"]=="audit" for x in rec):
            np.testing.assert_allclose(index,fit["metrics"]["r1_"+name],atol=1e-8)
    residual=(observed-calc)/sigma
    ss=residual[working]@residual[working]
    for role in ("audit","excluded"):
        mask=np.array([row["role"]==role for row in rec])
        if mask.any():
            fo=np.maximum(observed[mask],0)**.5
            score=report["data"]["residuals_"+role]
            assert score["n"]==int(mask.sum())
            np.testing.assert_allclose(score["R1_all"],np.sum(abs(fo-calc[mask]**.5))/np.sum(fo),atol=1e-8)
            np.testing.assert_allclose(score["chi2_sigma"],residual[mask]@residual[mask],rtol=1e-8)
    np.testing.assert_allclose(ss,results["chi2_sigma"],rtol=1e-8)
    if "diagnostics" in report["data"]:
        d=report["data"]["diagnostics"]
        z=(observed-calc)/sigma
        np.testing.assert_allclose(d["all"]["rms_z"],np.sqrt(np.mean(z*z)),rtol=1e-7,atol=1e-8)
        np.testing.assert_allclose(d["all"]["mad_sigma"],1.482602218505602*np.median(abs(z-np.median(z))),rtol=1e-7,atol=1e-8)
        for k in ("by_domain","by_resolution","by_signal","by_role"):
            assert sum(s["n"] for s in d[k])==len(rec)
            np.testing.assert_allclose(sum(s["chi_squared"] for s in d[k]),z@z,rtol=1e-7,atol=1e-7)
    if job["hklf"]==5:
        assert not (p/"refined.fcf").exists()
        assert len(rec)==len(fit["groups"])
        if "weighting" in fit:
            scheme=fit["weighting"]
            weights=np.array(json.loads((p/"weighting.json").read_text())["sqrt_weight"])
            weighted=np.sum(((observed-calc)*weights)**2)
            np.testing.assert_allclose(ss,scheme["chi_squared_sigma"],rtol=1e-8)
            np.testing.assert_allclose(weighted,fit["scores"]["work"]["chi_squared"],rtol=1e-8)
            np.testing.assert_allclose(report["metrics"]["GoF"],scheme["GooF"],rtol=1e-8)
            np.testing.assert_allclose(report["metrics"]["wR_ref"],scheme["wR2"],rtol=1e-8)
        else:
            np.testing.assert_allclose(ss,fit["scores"]["work"]["chi_squared"],rtol=1e-8)
        assert "domain_fraction_status" in report["data"]["calculation"]["summary"]
        print("domain fractions",fit["domain_fractions"],fit["domain_fraction_status"])
    elif len(fit.get("twin_fractions",[]))<2:
        block=g.cif.read_file(str(p/"refined.fcf")).sole_block()
        for name,values in [("F_squared_calc",calc),("F_squared_sigma",sigma),("F_squared_meas",observed)]:
            f=np.array(list(block.find_values("_refln_"+name)),float)
            np.testing.assert_allclose(values,f)
        np.testing.assert_allclose(report["metrics"]["fcf_R1_all"],results["R1_all"],atol=1e-8)
    print(p.name,job["hklf"],len(rec),job["rows"],results["R1_gt"],report["counts"])

def compare_solution(ref,job):
    # P21/c: eight equivalent half-cell origin choices, plus the given operations.
    from scipy.optimize import linear_sum_assignment
    source=g.make_small_structure_from_block(next(b for b in g.cif.read_file(str(ref)) if b.find_value("_atom_site_label") or len(b.find_values("_atom_site_label"))))
    final=g.read_small_structure(str(job/"refined.cif"))
    assert source.spacegroup.number==14 and final.spacegroup.number==14
    a=[x for x in source.sites if not x.element.is_hydrogen]
    b=[x for x in final.sites if not x.element.is_hydrogen]
    assert len(a)==len(b)
    best=None
    for shift in itertools.product([0,.5],repeat=3):
        def distance(x,y):
            if x.element.name!=y.element.name:return 1e4
            return min(source.cell.find_nearest_pbc_image(x.fract,g.Fractional(*(np.array(op.apply_to_xyz(list(y.fract)))+shift))).dist() for op in final.spacegroup.operations())
        mat=np.array([[distance(x,y) for y in b] for x in a])
        u,v=linear_sum_assignment(mat)
        fit=(np.mean(mat[u,v]**2)**.5,max(mat[u,v]),shift)
        best=fit if best is None else min(best,fit)
    print("non-hydrogen RMSD, maximum and origin",best)
    assert best[0]<.04 and best[1]<.07
    return best

if __name__=="__main__":
    for folder in sys.argv[1:]:verify(Path(folder))
