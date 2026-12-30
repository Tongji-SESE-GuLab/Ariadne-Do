"""Independent YZ2080 reconstruction check. Label-free P 21/c assignment, periodic bonds and angles."""
import json,sys,subprocess,tempfile,itertools
from pathlib import Path
import numpy as np
import gemmi as g
from scipy.optimize import linear_sum_assignment

exe=Path(sys.argv[1]).resolve()
case=Path(__file__).resolve().parents[1]/'examples'/'hklf4'

def invoke(*args):
    t=subprocess.run([exe,*args,'--fail-on','none'],capture_output=True,text=True)
    assert not t.returncode,(args,t.stdout[:500],t.stderr[:400])
    return t.stdout

def read(path):
    return json.loads(path.read_text())

def positions(path):
    s=g.read_small_structure(str(path))
    return s,list(s.sites)

def check(job,reference):
    fit=read(job/'result.json')
    m,atoms=positions(job/'analysis.cif')
    parsed=g.cif.read_file(str(reference)).sole_block()
    orig,ref=positions(reference)
    assert len(ref)==len(atoms)==9
    scores={}
    for key,tag in [('r1_gt','R_factor_gt'),('r1_all','R_factor_all'),('wr2','wR_factor_ref'),('gof','goodness_of_fit_ref'),('restraint_residual_count','number_restraints'),('n_parameters','number_parameters')]:
        text=parsed.find_value('_refine_ls_'+tag)
        x=float(text)
        calc=fit['metrics'][key]
        scores[key]=[x,calc]
        assert abs(calc-x)<=0.50000001*10**(-len(text.partition('.')[2])),scores
    assert fit['jacobian_rank']==fit['diffraction_jacobian_rank']==70 and fit['success']
    assert abs(fit['combined_GooF']-float(parsed.find_value('_refine_ls_restrained_S_all')))<.0005
    assign=None
    for shift in itertools.product([0,.5],repeat=3):
        def dist(a,b):
            if a.element!=b.element:return 1e5
            return min(orig.cell.find_nearest_pbc_image(a.fract,g.Fractional(*(np.array(sym.apply_to_xyz(list(b.fract)))+shift))).dist() for sym in m.spacegroup.operations())
        matrix=np.asarray([[dist(a,b) for b in atoms] for a in ref])
        u,v=linear_sum_assignment(matrix)
        if assign is None or np.linalg.norm(matrix[u,v])<assign[0]:
            assign=(np.linalg.norm(matrix[u,v]),shift,{ref[i].label:(atoms[j].label,float(matrix[i,j]))for i,j in zip(u,v)})
    rmsd={};mx={}
    for h in (False,True):
        name='hydrogen' if h else 'other'
        d=[assign[2][a.label][1] for a in ref if a.element.is_hydrogen==h]
        mx[name]=max(d);rmsd[name]=float(np.sqrt(np.mean(np.array(d)**2)))
    assert mx['hydrogen']<.07 and mx['other']<.008,(mx,assign)
    group=read(job/'hydrogen.json')['groups'][0]
    assert group['parent']==assign[2]['N3'][0]
    lookup={a.label:a for a in atoms}
    parent=lookup[group['parent']]
    hs=[lookup[h]for h in group['hydrogens']]
    P=m.cell.orthogonalize(parent.fract)
    vectors=np.array([list(m.cell.orthogonalize(a.fract)-P)for a in hs])
    lengths=np.linalg.norm(vectors,axis=1)
    angle=np.rad2deg(np.arccos(np.dot(*vectors)/np.prod(lengths)))
    assert np.max(abs(lengths-0.88))<.02 and abs(angle-124)<1
    y=fit['structure']['atoms']
    val={a['label']:a['u_iso']for a in y}
    for a in hs:assert abs(val[a.label]-1.2*val[parent.label])<1e-13
    z=fit['restraint_statistics']['items'][0]['residuals'][0]
    assert abs(z-(lengths[1]-lengths[0])/.02)<1e-6
    print(json.dumps({'article':'10.1107/S2056989026005335','reference_and_fit':scores,'restrained_S':fit['combined_GooF'],'origin':assign[1],'assignment_A':assign[2],'rmsd_A':rmsd,'max_displacement_A':mx,'N_H_A':lengths.tolist(),'H_N_H_deg':angle,'similarity_z':z},indent=2))

def cases():
    with tempfile.TemporaryDirectory()as temp:
        d=Path(temp)
        out=d/'hydrogens.cif'
        invoke('hydrogen',case/'model.cif','--hkl',case/'data.hkl','-o',out)
        hyd=positions(out)[1]
        assert len(hyd)==9 and sum(a.element.is_hydrogen for a in hyd)==2
        t=json.loads(invoke('inspect',out,'--hkl',case/'data.hkl','--json'))['reports'][0]
        assert t['metrics']['parameters']==70 and t['metrics']['restraint_residuals']==1 and t['data']['decision']['status']=='ready'
        out2=d/'idempotent.cif'
        invoke('hydrogen',out,'-o',out2)
        assert len(positions(out2)[1])==9
        # Methane fragments across the cell boundary, ethanol CH3/CH2/OH,
        # phenyl ring and disordered sites use distinct treatments.
        text="""data_S
_cell_length_a 12
_cell_length_b 12
_cell_length_c 12
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_space_group_name_H-M_alt 'P 1'
_diffrn_radiation_wavelength 0.71073
_chemical_formula_sum 'C2 H6 O'
_cell_formula_units_Z 1
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
_atom_site_U_iso_or_equiv
C1 C .955 .3 .3 1 .02
C2 C .082 .3 .3 1 .02
O1 O .125 .411 .3 1 .02
"""
        inp=d/'ethanol.cif';inp.write_text(text)
        data=json.loads(invoke('hydrogen',inp,'--json'))['reports'][0]['data']['hydrogen']
        assert data['new_hydrogen_sites']==6 and not data['review'],data
        assert {a['parent']:len(a['positions']) for a in data['groups']}=={'C1':3,'C2':2,'O1':1}
        xyz={t.split()[0]:np.array(t.split()[2:5],float)for t in text.splitlines() if t.startswith(('C1 ','C2 ','O1 '))}
        for q in data['groups']:
            for p in q['positions']:
                assert abs(12*np.linalg.norm(p['fractional']-xyz[q['parent']])-q['initial_distance_A'])<1e-10
        phenyl=text.split('C1 C')[0].replace('C2 H6 O','C6 H6')
        for k in range(6):
            u=k*np.pi/3
            phenyl+=f'C{k+1} C {.5+1.397*np.cos(u)/12} {.5+1.397*np.sin(u)/12} .5 1 .016\n'
        inp.write_text(phenyl)
        data=json.loads(invoke('hydrogen',inp,'--json'))['reports'][0]['data']['hydrogen']
        assert data['new_hydrogen_sites']==6 and all(q['style']=='riding'for q in data['groups'])
        inp.write_text(text.replace('C1 C .955 .3 .3 1','C1 C .955 .3 .3 .45'))
        data=json.loads(invoke('hydrogen',inp,'--json'))['reports'][0]['data']['hydrogen']
        assert any(q.get('parent')=='C1' for q in data['review'])
        print('Periodic tetrahedral and trigonal sites, partial occupation, re-import and repeated completion verified.')

if __name__=='__main__':
    if len(sys.argv)==4:check(*map(Path,sys.argv[2:]))
    else:cases()
