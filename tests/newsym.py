"""Construct P1 cells via Gemmi and recover displaced origins and full orbits."""
from pathlib import Path
import subprocess, json, sys, tempfile, itertools
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import gemmi as g
from scipy.optimize import linear_sum_assignment

exe=Path(sys.argv[1]).resolve()
def run(*args,bad=False):
    p=subprocess.run([exe,*args,"--json","--fail-on","none"],capture_output=True,timeout=90)
    assert p.returncode==(2 if bad else 0),(args,p.returncode,p.stderr[:220],p.stdout[-520:])
    return json.loads(p.stdout)["reports"][0]
def dims(group):
    s=group.crystal_system_str()
    if s=='triclinic':return [19,23,28,81,78,83]
    if s=='monoclinic':return [19,23,28,90,108,90]
    if s=='orthorhombic':return [19,23,28,90,90,90]
    if s in ['hexagonal','trigonal']:return [29,29,36,90,90,120]
    if s=='tetragonal':return [31,31,39,90,90,90]
    return [42,42,42,90,90,90]
def cif(cell,xyz,syms,u=None,sg='P 1',occ=None):
    body="data_shifted\n_diffrn_radiation_wavelength 0.71073\n"
    for k,v in zip(["length_a","length_b","length_c","angle_alpha","angle_beta","angle_gamma"],cell):
        body+=f"_cell_{k} {v}\n"
    body+=f"""_space_group_name_H-M_alt '{sg}'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
"""
    if u is None:body+="_atom_site_U_iso_or_equiv\n"
    for i,(p,s) in enumerate(zip(xyz,syms)):
        body+=f"{s}{i} {s} "+' '.join(f'{x:.14f}' for x in p)+(' 1' if occ is None else f' {occ[i]}')+(' 0.025' if u is None else '')+'\n'
    if u is not None:
        body+='loop_\n_atom_site_aniso_label\n'+''.join(f'_atom_site_aniso_U_{z}\n'for z in ['11','22','33','12','13','23'])
        for i,(s,m) in enumerate(zip(syms,u)):
            body+=f"{s}{i} "+' '.join(f'{x:.12f}' for x in m[[0,1,2,0,0,1],[0,1,2,1,2,2]])+'\n'
    return body
def transform(cell):
    c=g.UnitCell(*cell)
    a=np.array(c.orth.mat)
    return a,a@np.diag(c.reciprocal().parameters[:3])
def check(n,auto=False):
    rng=np.random.default_rng(n*71+1221)
    sg=g.get_spacegroup_reference_setting(n)
    ops=list(sg.operations())
    cell=dims(sg)
    a,b=transform(cell)
    t=rng.uniform(-.48,.48,3)
    coords=[];u=[];el=[]
    for symbol,p in [('Br',[.138482,.231713,.305971]),('O',[.013123,.043885,.17893])]:
        z=rng.normal(size=(3,3))
        cov=z@z.T*.002+.025*np.eye(3)
        for op in ops:
            x=np.array(op.apply_to_xyz(p))
            q=a@np.array(op.rot)@np.linalg.inv(a)/op.DEN
            y=np.linalg.inv(b)@q
            coords.append((x-t)%1)
            el.append(symbol)
            u.append(y@cov@y.T)
    xyz=np.asarray(coords);u=np.asarray(u)
    with tempfile.TemporaryDirectory() as td:
        source=Path(td)/"model.cif"
        source.write_text(cif(cell,xyz,el,u))
        r=run('newsym',source,"--sg","auto" if auto else sg.xhm(),"--tolerance",".001")
        result=r["data"]["projection"]
        assert result["asu_sites"]==2 and result["IT_number"]==n and result["images"]==len(xyz),result
        assert result["max_site_shift_A"]<1e-6 and result["rms_tensor_change_A2"]<1.e-9,result
        fresh=g.cif.read_string(r['data']['content']).sole_block()
        assert g.find_spacegroup_by_name(g.cif.as_string(fresh.find_value('_space_group_name_H-M_alt'))).number==n
        for j,row in enumerate(fresh.find('_atom_site_',['label','fract_x','fract_y','fract_z'])):
            start=np.array(list(map(float,list(row)[1:])))
            delta=np.array([op.apply_to_xyz(start)for op in ops])[:,None,:]-result['origin_shift_add_to_input']-xyz[j*len(ops):(j+1)*len(ops)]
            dist=np.linalg.norm((delta-np.rint(delta))@a.T,axis=-1)
            assert np.max(dist[linear_sum_assignment(dist)])<1.e-7,(n,start,result)
        return len(ops)
def tests(root):
    path=root/"low.cif";meas=root/"meas.hkl"
    cell=[13.,19.,7.,90.,90.,90.]
    model=g.SpaceGroup("P 21 21 2")
    sg=g.SpaceGroup("P c c n")
    hkls=[x for x in itertools.product(range(5),repeat=3)if any(x) and not model.operations().is_systematically_absent(x)]
    ext=[h for h in hkls if sg.operations().is_systematically_absent(h)]
    meas.write_text(''.join(f'{h} {k} {l} {12. if (h,k,l) in ext[:4] else -0.3} 1.0\n'for h,k,l in hkls))
    xyz=np.array([[.17,.11,.28],[.13,.21,.36],[.34,.47,.09]])
    pts=np.vstack((xyz,.5-xyz+np.array([.012,.015,.013])/cell[:3]))
    syms=['C','O','Br']*2
    path.write_text(cif(cell,pts,syms,sg=model.xhm()))
    trial=root/'trial'
    v=run("newsym",path,"--hkl",meas,"--out-dir",trial)
    p=v["data"]["projection"]
    assert p['IT_number']==56 and p['review_required'] and p['extinction_test']['above_5sigma']==4,p
    assert p['extinction_test']['new_absences_measured']==len(ext)
    assert abs(p['max_site_shift_A']-.5*np.linalg.norm([.012,.015,.013]))<1.e-7,p
    assert p['asu_sites']==3 and len(json.load((trial/'model.json').open())['atoms'])==3
    assert json.load((trial/'projection.json').open())['projection']==p
    assert sum(1 for _ in open(trial/'data.hkl'))==len(hkls)+1
    assert run("check",trial/"model.cif")["metrics"]["sites_cell"]==24
    low=run("symmetry",path,"--hkl",meas)["data"]["supergroups"]
    assert low[0]["IT_number"]==56 and low[0]["extinction_test"]==p["extinction_test"]
    print('P 21 21 2 to P c c n',p['origin_shift_add_to_input'],len(ext),'new absences and 4 > 5 sigma')
    v=run("newsym",trial/"model.cif","--sg","P 1")
    assert v["data"]["projection"]["asu_sites"]==24
    path.write_text(cif(cell,pts,syms,sg=model.xhm(),occ=[1.,1.,.5,1.,1.,1.]))
    run("newsym",path,"--sg","P c c n",bad=True)
    path.write_text(cif(cell,pts,syms,sg=model.xhm()))
    run("newsym",path,"--sg","P c c n","--shift","0,0,0",bad=True)
    site=[[.5,.5,.5],[.13,.21,.26],[-.13,-.21,-.26]]
    path.write_text(cif(cell,site,['Br','C','C']))
    f=root/'free.csv'
    f.write_text('h,k,l,I,sigma,role\n1,2,3,100,1,work\n-1,-2,-3,20,1,work\n3,2,1,400,1,work\n-3,-2,-1,300,1,audit\n')
    r=run('newsym',path,'--sg','P -1','--hkl',f,'--out-dir',root/'fit')
    q=r['data']['projection']
    assert q['special_sites']==1 and q['asu_sites']==2 and q['images']==3
    assert q['equivalence_test']['above_5sigma']==1 and q['equivalence_test']['cross_role_Friedel_families']==1
    assert abs(q['equivalence_test']['chi_square']-3200.)<1e-7 and not (root/'fit/data.hkl').exists()
    assert json.load((root/'fit/reflections.json').open())['free_flags']==[False,False,False,True]
    print("special position, subgroups, site occupancy, original roles, 1 conflicting family")
    target=g.SpaceGroup('P 4')
    first=np.array([.175,.26,.33])
    cell=[10.001,9.999,16.,90.,90.,90.]
    data=[op.apply_to_xyz(first) for op in target.operations()]+[[0.,0.,.17]]
    path.write_text(cif(cell,data,['C']*4+['O']))
    v=run("newsym",path,"--sg","P 4")
    p=v['data']['projection']
    assert abs(p['cell'][0]-p['cell'][1])<1.e-10 and 0.000099<p['max_principal_strain']<.000101
    run('newsym',path,"--sg","P 4","--lattice-strain","0.00001",bad=True)
    print("P4 metric strain",p['max_principal_strain'])
if __name__=="__main__":
    with tempfile.TemporaryDirectory() as d:tests(Path(d))
    auto="--auto" in sys.argv
    cases=[int(arg) for arg in sys.argv[2:] if arg!="--auto"] or list(range(2 if auto else 1,231))
    def attempt(n):
        try:return check(n,auto)
        except Exception as e:print("problem",n,str(e)[:550],flush=True);return None
    with ThreadPoolExecutor(3) as pool:counts=list(pool.map(attempt,cases))
    print("auto" if auto else "specified",len(counts)-counts.count(None),"of",len(counts),"space groups.",sum(x or 0 for x in counts)*2,"input sites with Cartesian tensors.")
    assert all(counts)
