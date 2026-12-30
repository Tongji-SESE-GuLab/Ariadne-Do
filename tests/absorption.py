"""Independently check shape integrals, mixed overlap groups and direction cosines."""
from pathlib import Path
import json, subprocess, sys, tempfile, math
import numpy as np
import gemmi as g
from scipy.integrate import quad
from scipy.stats import qmc

exe=Path(sys.argv[1]).resolve()
def call(*args,fail=False):
    res=subprocess.run([exe,*args,"--fail-on","none"],capture_output=True,text=True)
    assert res.returncode==(2 if fail else 0),(args,res.stderr[:500],res.stdout[:600])
    return res.stdout
def run(name,*args):
    return json.loads(call(name,*args,"--json"))["reports"][0]
def rays(vecs):
    return [dict(incident=list(a),diffracted=list(b)) for a,b in vecs]
def values(r):
    assert not r["error"]
    return np.array([x["transmission"] for x in r["data"]["transmission"]])
def unit(v):
    return v/np.linalg.norm(v,axis=-1,keepdims=True)
with tempfile.TemporaryDirectory() as td:
    folder=Path(td)
    shape=folder/"shape.json"
    def save(**kw):
        shape.write_text(json.dumps(kw))
        return shape
    x=np.array([1.,0.,0.]);y=np.array([0.,1.,0.])
    a,b,c=(.14,.1,.08)
    mu=13.199
    sizes=np.array([a,b,c])
    trans=lambda u:-math.expm1(-u)/u
    special=[(x,x),(x,-x),(x,y),(-y,-x)]
    rng=np.random.default_rng(573)
    vecs=special+list(zip(unit(rng.normal(size=(11,3))),unit(rng.normal(size=(11,3)))))
    vecs+=[(-o,-i) for i,o in vecs[4:]]
    save(box_mm=list(sizes),mu_mm_inverse=mu,rays=rays(vecs))
    p=run("abst",shape)
    t=values(p)
    assert p["metrics"]["max_relative_volume_error"]<5e-11
    assert abs(p["metrics"]["crystal_volume_mm3"]-a*b*c)<1.e-14
    np.testing.assert_allclose(t[:4],[math.exp(-mu*a),trans(2*mu*a),trans(mu*a)*trans(mu*b),trans(mu*a)*trans(mu*b)],rtol=1.e-12)
    np.testing.assert_allclose(t[4:15],t[15:],atol=1e-12)
    np.testing.assert_allclose(values(run("absorption",shape,"--mu","0")),1.,atol=2.e-13)
    q=values(run("absg",shape,"--order","18"))
    assert abs(q-t).max()<1.2e-4,abs(q-t).max()
    points=qmc.Sobol(3,scramble=True,seed=165).random_base2(17)
    def distance(w):
        return np.min(np.where(w>0,1-points,points)*(sizes/np.abs(w)),axis=1)
    other=np.array([np.mean(np.exp(-mu*(distance(-i)+distance(o)))) for i,o in vecs[4:15]])
    assert np.max(abs(other-t[4:15]))<2.e-5,(other,t[4:15])
    print("polyhedron vs Sobol max |ΔT|",np.max(abs(other-t[4:15])),"Gauss",abs(q-t).max())
    cell=g.UnitCell(7,9,10,74,108,99)
    B=np.linalg.inv(np.array(cell.orth.mat).T)
    normals=unit(B.T)
    faces=[{"hkl":h.tolist(),"distance_mm":d/2} for sign in (1,-1) for h,d in zip(sign*np.eye(3,dtype=int),sizes)]
    save(faces=faces,mu_mm_inverse=mu,rays=rays(vecs),cell=list(cell.parameters))
    h=run("absorption",shape)
    assert abs(h["metrics"]["crystal_volume_mm3"]-a*b*c/abs(np.linalg.det(normals)))<1e-13
    np.testing.assert_allclose(values(h),values(run("absg",shape,"--order","19")),atol=2e-4)
    assert h["metrics"]["max_relative_volume_error"]<1.e-10
    save(faces=faces[:-1],mu_mm_inverse=mu,rays=rays(special),cell=list(cell.parameters))
    call("abst",shape,fail=True)
    rad=.083
    save(sphere_radius_mm=rad,mu_mm_inverse=mu,rays=rays(special))
    s=values(run("absorption",shape,"--order","32"))
    expected=[quad(lambda u:3*u**2*math.exp(-2*mu*rad*u),0,1)[0],quad(lambda u:3*u**2*trans(4*mu*rad*u),0,1)[0]]
    np.testing.assert_allclose(s[:2],expected,atol=3e-14)
    print("spherical forward and reverse",s[:2])
    # Six direction cosines measured along non-orthogonal reciprocal axes.
    hkl=folder/"angles.hkl"
    idx=[[1,2,1],[-2,3,1],[0,1,1]]
    pairs=[];records=""
    wl=.71073
    for k,h in enumerate(idx):
        q=B@h
        mid=unit(np.cross(q,[0,1,0]))*np.sqrt(1-(wl*np.linalg.norm(q)/2)**2)
        i=mid-wl*q/2;o=mid+wl*q/2
        pairs.append((i,o))
        raw=np.stack([normals@(-i),normals@o],axis=1).ravel()
        records+="".join(f"{j:4}" for j in h)+f"{-10+k:8.2f}{.3:8.2f}{5:4}"+"".join(f"{j:8.5f}" for j in raw)+"\n"
    hkl.write_text(records)
    spec=dict(box_mm=list(sizes),mu_mm_inverse=mu,bragg_tolerance=.0001)
    save(**spec,hkl_cosines=dict(order="paired",basis="reciprocal",first="source"))
    cmd=[hkl,"--shape",shape,"--cell",",".join(map(str,cell.parameters)),"--wavelength",str(wl)]
    out=run("absorption",*cmd)
    assert out["metrics"]["max_bragg_vector_error"]<2.e-5
    result=run("xprep",*cmd)
    np.testing.assert_allclose(values(result),values(out))
    save(**spec,rays=rays(pairs))
    np.testing.assert_allclose(values(out),values(run("absorption",*cmd)),atol=5e-6)
    save(**spec,rays=rays([(-i,o) for i,o in pairs]))
    call("absorption",*cmd,fail=True)
    # Both HKLF5 rows in group 1 share a single transmission, even with negative intensity.
    multi=folder/"group.hkl"
    multi.write_text("1 1 2 -20 1 -1\n3 -2 4 -20 1 2\n4 5 1 90 3 1\n")
    save(box_mm=list(sizes),mu_mm_inverse=mu,rays=rays(special[:2]))
    s=call("absorption",multi,"--shape",shape,"--cell","9,10,11,90,90,90","--format","hkl")
    for row,want,T in zip(s.splitlines(),[(-20.,1.),(-20.,1.),(90.,3.)],[t[0],t[0],t[1]]):
        np.testing.assert_allclose([float(row[12:20]),float(row[20:28])],np.array(want)/T,atol=.001)
    print("HKLF5 per-group correction and Bragg-checked direction cosines passed")
