"""Recover special-position atoms from independent Gemmi orbits and NumPy amplitudes."""
import json
import sys
import tempfile
import subprocess
import numpy as np
import gemmi as g
from pathlib import Path

exe=Path(sys.argv[1]).resolve()
backend=sys.argv[2] if len(sys.argv)>2 else "cpu"

def call(*args):
    run=subprocess.run([exe,*args,"--json","--fail-on","none"],capture_output=True)
    assert run.returncode==0,(args,run.stdout[:900],run.stderr[:450])
    report=json.loads(run.stdout)["reports"][0]
    assert not report["error"],report["findings"][:2]
    return report

def site(label,el,x,U,occ=1.,disp=(0.,0.),move=False,refine_u=True,refine_occ=False):
    return dict(label=label,element=el,frac=list(x),u_iso=np.trace(U)/3,u_aniso=U.tolist(),
        occupancy=occ,f_prime=disp[0],f_double_prime=disp[1],refine_xyz=move,refine_u=refine_u,refine_occupancy=refine_occ)

def stabilizer(x,ops,A):
    for op in ops:
        y=np.array(op.apply_to_xyz(x))
        if np.max(abs(y-x-np.rint(y-x)))<1.e-9:
            yield A@np.array(op.rot)/op.DEN@np.linalg.inv(A)

def simulate(cell,ops,atoms,h):
    # Every physical site enters once, including partial occupancy and dispersion.
    A=np.array(cell.orth.mat)
    q=h@np.linalg.inv(A)
    terms=np.zeros(len(h),complex)
    for atom in atoms:
        el=g.Element(atom["element"])
        it=el.it92
        f=np.array([it.calculate_sf(x) for x in (q*q).sum(axis=1)/4])
        f=f+atom["f_prime"]+1j*atom["f_double_prime"]
        orbit=[]
        for op in ops:
            pos=np.array(op.apply_to_xyz(atom["frac"]))
            if any(np.max(np.abs((pos-p)-np.rint(pos-p)))<1e-8 for p in orbit):continue
            orbit.append(pos)
            mat=A@np.array(op.rot)/op.DEN@np.linalg.inv(A)
            U=mat@atom["u_aniso"]@mat.T
            terms+=atom["occupancy"]*f*np.exp(2j*np.pi*h@pos-2*np.pi**2*(q@U*q).sum(axis=1))
    return 1.62*abs(terms)**2

def run(path,sg,pars,x=None,dx=None,num=0):
    cell=g.UnitCell(*pars)
    A=np.array(cell.orth.mat)
    group=g.find_spacegroup_by_name(sg)
    ops=group.operations()
    h=np.array(g.make_miller_array(cell,group,.69))
    if x is None:
        atoms=[site("Na1","Na",[0.]*3,np.eye(3)*.023,disp=(.101,.004)),
               site("Cl1","Cl",[.5]*3,np.eye(3)*.018,disp=(.512,.31))]
    else:
        x=np.array(x)
        u=np.array([[.036,.005,.003],[.005,.044,-.004],[.003,-.004,.028]])
        u=np.mean([s@u@s.T for s in stabilizer(x,ops,A)],axis=0)
        atoms=[site("Ni1","Ni",x,u,.83,(.8,.32),True,True,True),
            site("Ni2","Ni",[.072,.312,.779],np.eye(3)*.027,1.,(.13,.45),False,False)]
    y=simulate(cell,ops,atoms,h)
    true=json.loads(json.dumps(atoms))
    for atom in atoms:
        if not atom["refine_u"]:continue
        atom["u_aniso"]=(np.array(atom["u_aniso"])*1.08).tolist()
        if x is not None:
            atom["frac"]=list(x+dx)
            atom["occupancy"]=.89
    model=dict(schema_version=1,spacegroup=sg,cell=dict(zip(("a","b","c","alpha","beta","gamma"),pars)),
               atoms=atoms,wavelength=.71073,sym_ops=[op.triplet() for op in ops])
    refl=dict(hkl=h.tolist(),intensity=y.tolist(),sigma=(.15+.02*np.sqrt(y)).tolist(),batch=(np.arange(len(y))%12+39).tolist())
    stem=path/sg.replace(" ","").replace("/","-")
    stem.mkdir()
    m=stem/"model.json"
    m.write_text(json.dumps(model))
    d=stem/"data.json"
    d.write_text(json.dumps(refl))
    job=stem/"out"
    pre=call("inspect",m,"--hkl",d)
    assert pre["data"]["decision"]["status"]=="ready"
    assert len(pre["data"]["site_symmetry"])==(2 if x is None else 1)
    rep=call("refine",m,"--hkl",d,"--backend",backend,"--out-dir",job)
    summary=rep["data"]["calculation"]["summary"]
    assert summary["success"] and summary["jacobian_rank"]==summary["n_parameters"]==num,(sg,summary["message"],summary["n_parameters"])
    assert rep["data"]["decision"]["R1_work"]<1.5e-6
    assert abs(summary["scale"]-1.62)<4e-6
    refined=json.loads((job/"refined.json").read_text())
    for u,v in zip(true,refined["atoms"]):
        for k in ("frac","occupancy","u_aniso","f_prime","f_double_prime"):
            np.testing.assert_allclose(u[k],v[k],atol=2e-6,err_msg=sg+" "+k)
    cov=json.loads((job/"covariance.json").read_text())
    n=len(cov["values"])
    C=np.zeros((n,n))
    C[np.tril_indices(n)]=cov["lower"]
    C=C+np.tril(C,-1).T
    assert np.linalg.matrix_rank(C,tol=np.max(abs(C))*1e-9)==num-1
    assert np.linalg.eigvalsh(C).min()>-1e-10*np.max(abs(C))
    for i,atom in enumerate(true):
        j=i*10
        for r in stabilizer(atom["frac"],ops,A):
            transform=np.linalg.inv(A)@r@A
            np.testing.assert_allclose((np.eye(3)-transform)@C[j:j+3],0,atol=1e-16)
            for v in C[j+4:j+10].T:
                U=v[np.array([[0,3,4],[3,1,5],[4,5,2]])]
                np.testing.assert_allclose(r@U@r.T,U,atol=1e-16)
    print(sg,"work",len(y),"rank",num,"R1",rep["data"]["decision"]["R1_work"],"backend",summary["numeric_backend"],flush=True)
    # Ensure a second path using the exported model shares its per-site f'/f''.
    calc=call("reflections",job/"refined.json","--hkl",d)
    assert calc["metrics"]["Fc_R1_all"]<2.e-6,(sg,calc["metrics"]["Fc_R1_all"])

with tempfile.TemporaryDirectory() as td:
    root=Path(td)
    run(root,"F m -3 m",[7.2]*3+[90]*3,num=3)
    run(root,"P 1 2/m 1",[8,9,10,90,102,90],[.152,.5,.371],[.002,0,-.003],8)
    run(root,"P 4 m m",[9,9,11,90,90,90],[.186,.186,.164],[.003,.003,-.001],8)
    run(root,"P 3",[8,8,11,90,90,120],[1/3,2/3,.318],[0,0,.003],5)
