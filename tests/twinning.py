"""Independent law recovery from signed overlaps and partial reciprocal coincidences."""
from pathlib import Path
import subprocess, json, tempfile, sys, itertools
import numpy as np
import gemmi as g

exe=Path(sys.argv[1]).resolve()
case=Path(__file__).resolve().parents[1]/"examples"/"hklf5"
def call(*args):
    run=subprocess.run([exe,*args,"--json","--fail-on","none"],capture_output=True)
    assert run.returncode==0,(run.stdout[:900],run.stderr[:500])
    report=json.loads(run.stdout)["reports"][0]
    assert not report["error"],report["findings"][:2]
    return report

def signed():
    r=call("twin",case/"model.cif","--hkl",case/"overlap.hkl")
    law=r["data"]["observed_twin_laws"][0]
    assert (law["groups"],law["status"],law["from_domain"],law["to_domain"])==(3082,"supported",1,2)
    assert law["within_half_index"]>3050
    assert abs(law["rotation_deg"]-180)<.01
    reported=[[1.0002,.0004,.2669],[.0004,-1.,-.0003],[-.0017,.0002,-1.0003]]
    np.testing.assert_allclose(law["hkl_matrix"],reported,atol=.0006)
    M=np.array(law["cartesian_matrix"])
    np.testing.assert_allclose(M.T@M,np.eye(3),atol=1e-12)
    print("VM4063",law["groups"],law["rotation_deg"],"max law deviation",np.max(abs(np.array(law["hkl_matrix"])-reported)))
    r=call("absolute",case/"model.cif","--hkl",case/"overlap.hkl")
    q=r["metrics"]
    assert q["isolated_observations"]==8410 and abs(q["quotient_x"])<.002
    assert abs(q["Hooft_y"])<.03 and q["Hooft_y_su"]<.03
    print("Singletons",q["isolated_observations"],q["absolute_difference_pairs"],"Hooft",q["Hooft_y"],q["Hooft_y_su"])

def partial(path):
    pars=[10.3,12.7,11.4,90.,99.4,90.]
    cell=g.UnitCell(*pars)
    A=np.array(cell.orth.mat)
    B=np.linalg.inv(A.T)
    axis=B[:,0]/np.linalg.norm(B[:,0])
    R=2*np.outer(axis,axis)-np.eye(3)
    T=A.T@R@B
    h=np.array(list(itertools.product(range(-10,11),repeat=3)))
    h=h[np.all(h!=0,axis=1)]
    q=h@B.T
    s=(q*q).sum(axis=1)*.25
    fc=np.zeros(len(h),complex)
    atoms=[]
    for i,(e,x,u) in enumerate([("S",[.31,.26,.81],.022),("P",[.14,.33,.78],.021),
            ("N",[.37,.21,.15],.023),("O",[.18,.21,.58],.036),("C",[.74,.78,.42],.031)]):
        atoms.append(dict(label=e+str(i+1),element=e,frac=x,u_iso=u))
        f=g.Element(e).it92
        fc+=np.exp(2j*np.pi*h@x-8*np.pi**2*u*s)*[f.calculate_sf(t) for t in s]
    model=path/"model.json"
    model.write_text(json.dumps(dict(spacegroup="P 1",atoms=atoms,
        cell=dict(zip(("a","b","c","alpha","beta","gamma"),pars)))))
    orig=abs(fc)**2
    values={tuple(x):f for x,f in zip(h,orig)}
    ht=h@T.T
    alt=np.round(ht).astype(int)
    mask=(np.linalg.norm(ht-alt,axis=1)<=.10)&np.any(h!=alt,axis=1)&np.any(h!=-alt,axis=1)
    secondary=np.array([values.get(tuple(x),0.) for x in alt])*mask
    assert np.count_nonzero(secondary)>150
    for frac,mode in [(.29,"untreated"),(.29,"accounted"),(0.,"clean")]:
        y=3.1*((1-frac)*orig+frac*secondary)
        file=y if mode=="accounted" else 3.1*(1-frac)*orig
        table=path/(mode+".fcf")
        table.write_text("data_synth\n_shelx_refln_list_code 4\nloop_\n_refln_index_h\n_refln_index_k\n_refln_index_l\n_refln_F_squared_calc\n_refln_F_squared_meas\n_refln_F_squared_sigma\n"+"".join(f"{i} {j} {k} {f:.10f} {v:.10f} {np.sqrt(v+1)*.1:.10f}\n" for (i,j,k),f,v in zip(h,file,y)))
        r=call("twin",model,"--fcf",table,"--mode","experiment")
        alerts={a["code"] for a in r["findings"]}
        assert ("PLAT930" in alerts)==(mode=="untreated"),(mode,alerts)
        assert ("PLAT931" in alerts)==(frac>0.),(mode,alerts)
        if frac>0.:
            t=r["data"]["noninteger_twin_IAM"]
            np.testing.assert_allclose(t["hkl_matrix"],T,atol=2.e-10)
            assert abs(t["fraction"]-frac)<2.e-5
            print("Synthetic",mode,"fraction",t["fraction"],t["overlaps"],"cross gain",t["opposite_half_SSE_reduction"])
        else:print("Synthetic clean control has no twin alerts")

signed()
with tempfile.TemporaryDirectory() as folder:
    partial(Path(folder))
