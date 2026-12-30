"""Compare cuts in an oblique cell to Gemmi's periodic CCP4 interpolation."""
from pathlib import Path
import csv,io,json,subprocess,sys,tempfile,xml.etree.ElementTree as ET
import numpy as np
import gemmi as g

exe=Path(sys.argv[1]).resolve()
case=Path(__file__).resolve().parents[1]/"examples"/"hklf4"
def run(*args,ok=True):
    v=subprocess.run([exe,"contour",case/"model.cif","--hkl",case/"data.hkl","--fail-on","none",*args],capture_output=True,text=True)
    assert v.returncode==(0 if ok else 2),(v.returncode,v.stderr[:1000],v.stdout[:900])
    return v.stdout

with tempfile.TemporaryDirectory() as d:
    root=Path(d)
    for j,(kind,cmd) in enumerate([
        ("difference",["--plane-hkl","1,-1,2","--center","-1/3,1.01,0.57","--section-offset","-0.4"]),
        ("2fo-fc",["--atoms","N1,C1,Br1"]),
        ("patterson",["--plane-hkl","0,0,1"]),
        ("fo",["--atoms","Br1,N2,C2","--section-mode","bisector"]),
        ("fc",["--atoms","Br1,N2@1_545","--section-mode","perp"]),
    ]):
        path=root/f"C {j}.map"
        args=[*cmd,"--map-type",kind,"--span","9,7","--samples","71"]
        r=json.loads(run(*args,"--json","--full","--map",path))["reports"][0]
        assert not r["error"],r
        sec=r["data"]["section"]
        grid=g.read_ccp4_map(str(path),setup=True).grid
        axes=np.array(sec["axes_cartesian"])
        np.testing.assert_allclose(axes@axes.T,np.eye(3),atol=1e-10)
        np.testing.assert_allclose(np.cross(*axes[:2]),axes[2],atol=1e-10)
        A=np.array(grid.unit_cell.orth.mat)
        origin=np.array(sec["center_fractional"])
        if j==0:
            q=np.array([1,-1,2])@np.linalg.inv(A)
            np.testing.assert_allclose(q/np.linalg.norm(q),axes[2],atol=1e-6)
            np.testing.assert_allclose(A@(origin-[-1/3,1.01,.57]),-.4*axes[2],atol=2e-7)
        rows=np.array(r["data"]["section_values"])
        assert rows.shape[::-1]==tuple(sec["shape_xy"])
        v,u=np.meshgrid(np.linspace(-3.5,3.5,rows.shape[0]),np.linspace(-4.5,4.5,rows.shape[1]),indexing="ij")
        frac=origin+(u[:,:,None]*axes[0]+v[:,:,None]*axes[1])@np.linalg.inv(A.T)
        test=np.array([grid.tricubic_interpolation(g.Fractional(*p)) for p in frac.reshape(-1,3)]).reshape(rows.shape)
        err=abs(rows-test).max()/abs(test).max()
        assert err<3e-6,(kind,err)
        print(kind,rows.size,"Gemmi max error / peak",err)
        assert abs(rows.min()-sec["min"]["density"])<1e-10
        if j==0:
            data=list(csv.DictReader(io.StringIO(run(*args,"--format","csv"))))
            np.testing.assert_allclose([float(x["density"]) for x in data],rows.ravel(),atol=1e-10)
            np.testing.assert_allclose([[float(x["frac_"+key]) for key in "xyz"] for x in data],frac.reshape(-1,3),atol=1e-7)
            svg=ET.fromstring(run(*args,"--levels","-0.1,0.10"))
            assert {float(p.attrib["data-density"]) for p in svg.iter() if "data-density" in p.attrib}=={-.1,.1}
        if j==2:
            assert not r["data"]["section_sites"]
            np.testing.assert_allclose(sec["max"]["fractional"],[0,0,0],atol=1e-9)
    run("--atoms","Br1,N2",ok=False)
    run("--plane-hkl","0,0,0",ok=False)
