"""Generate synthetic measured intensities independently of the Rust search."""
import sys, tempfile, subprocess, json
import gemmi as g
import numpy as np
from pathlib import Path

exe=Path(sys.argv[1]).resolve()
def experiment(td,sg,pars,method):
    cell=g.UnitCell(*pars)
    group=g.find_spacegroup_by_name(sg)
    ops=group.operations()
    hs=np.asarray(g.make_miller_array(cell,group,.86),int)
    s2=np.array([cell.calculate_1_d2(h)/4 for h in hs])
    sites=[("Br",[.162,.246,.334],.034),("O",[.345,.264,.405],.038),("N",[.273,.35,.507],.039),
           ("C",[.311,.462,.351],.041),("C",[.471,.593,.414],.036)]
    if sg=="P 1":sites=[("O" if t[0]=="Br" else t[0],*t[1:]) for t in sites]
    expanded=[(el,op.apply_to_xyz(p),u) for el,p,u in sites for op in ops]
    for i,(el,p,u)in enumerate(expanded):
        for _,q,_ in expanded[:i]:
            d=cell.find_nearest_pbc_image(g.Fractional(*p),g.Fractional(*q)).dist()
            assert d>.9,(sg,p,q,d)
    fc=np.zeros(len(hs),dtype=complex)
    for el,p,u in expanded:
        f=g.Element(el).it92
        fc+=np.exp(2j*np.pi*hs.dot(p)-8*np.pi**2*u*s2)*[f.calculate_sf(t) for t in s2]
    x=Path(td)/"experiment.hkl"
    y=3.7*np.abs(fc)**2
    x.write_text("".join(f"{h} {k} {l} {val:.10f} {np.sqrt(val+.1)*.02:.7f}\n" for (h,k,l),val in zip(hs,y)))
    args=[exe,"phase",x,"--cell",",".join(map(str,pars)),"--sg",sg,"--formula","C2 N O2" if sg=="P 1" else "C2 Br N O","--z",str(len(ops)),"--phasing",method,"--trials","6","--grid",".31","--iterations","160","--json"]
    proc=subprocess.run(args,capture_output=True)
    assert proc.returncode==0,(proc.stdout[:640],proc.stderr[:400])
    report=json.loads(proc.stdout)["reports"][0]
    fam=report["metrics"]["phasing_R1_all"]
    print(sg,method,len(hs),fam,flush=True)
    assert fam<.001,(fam,report["data"]["phase_trials"])
    b=g.cif.read_string(report["data"]["content"]).sole_block()
    assert len(b.find_values("_atom_site_label"))==len(sites)
    recovered=np.zeros(len(hs),complex)
    for site in g.make_small_structure_from_block(b).sites:
        f=site.element.it92
        for op in ops:
            p=op.apply_to_xyz(list(site.fract))
            recovered+=np.exp(2j*np.pi*hs.dot(p)-8*np.pi**2*site.u_iso*s2)*[f.calculate_sf(t) for t in s2]
    assert np.sum(abs(abs(recovered)-abs(fc)))/np.sum(abs(fc))<.001
with tempfile.TemporaryDirectory() as td:
    experiment(td,"P -1",[9,10,11,96,91,85],"patterson")
    experiment(td,"P 21 21 21",[12,13,14,90,90,90],"patterson")
    experiment(td,"P 1",[7,7.5,8,88,94,81],"dual-space")
