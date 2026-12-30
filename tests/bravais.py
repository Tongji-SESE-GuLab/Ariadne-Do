"""Exercise the conventional-cell search on independently scrambled bases."""
from pathlib import Path
import sys,json,subprocess,math,tempfile
import numpy as np
import gemmi as g

exe=Path(sys.argv[1]).resolve()
def report(*args):
    p=subprocess.run([exe,*map(str,args),"--json","--fail-on","none"],capture_output=True)
    assert not p.returncode,(args,p.stdout[-480:],p.stderr[:200])
    return json.loads(p.stdout)['reports'][0]
def cell(basis):
    size=np.linalg.norm(basis,axis=0)
    inner=(basis/size).T@(basis/size)
    return np.r_[size,np.degrees(np.arccos(inner[[1,0,0],[2,2,1]]))]
def fmt(values):return ','.join(f'{x:.13g}' for x in values)
lattices={
    'aP':(1,[4.3,6.83,9.17,68,93,101]),
    'mP':(10,[6.3,10.9,15,90,102.4,90]),'mC':(12,[12.1,5.3,8.7,90,111.4,90]),
    **{name:(num,[5.71,9.81,13.01,90,90,90])for name,num in zip(('oP','oC','oI','oF'),(47,65,71,69))},
    **{name:(num,[6.5,6.5,11.7,90,90,90]) for name,num in zip(('tP','tI'),(123,139))},
    'hP':(191,[7.1,7.1,18.2,90,90,120]),'hR':(166,[7.4,7.4,16.5,90,90,120]),
    **{name:(num,[6.2]*3+[90]*3) for name,num in zip(('cP','cI','cF'),(221,229,225))}
}
rng=np.random.default_rng(7356)
n=0
for symbol,(sg,p) in lattices.items():
    group=g.find_spacegroup_by_number(sg)
    initial=np.array(g.UnitCell(*p).orth.mat)
    pm=np.asarray(group.centred_to_primitive().rot)/24.
    for i in range(6):
        trans=np.eye(3)
        for _ in range(i+1):
            j,k=rng.choice(3,2,replace=False)
            trans[:,j]+=rng.choice([-2,-1,1,2])*trans[:,k]
        A=initial@pm@trans
        r=report('reduce','--cell',fmt(cell(A)),'--lattice-strain','0.00002')
        top=r['data']['bravais_candidates'][0]
        assert top['bravais']==symbol,(symbol,p,cell(A),r['info'],top)
        H=np.array(top['hkl_left_matrix'])
        X=np.array(top['fractional_left_matrix'])
        assert np.allclose(X.T@H,np.eye(3)) and np.linalg.det(H)>0
        assert np.allclose(cell(A@H.T),top['conventional_cell'],atol=1e-5)
        assert abs(np.linalg.det(H@pm)-1)<1e-6
        converted=H.T@pm
        assert np.allclose(converted,np.rint(converted))
        q=rng.integers(-20,21,3)
        assert np.allclose(np.linalg.inv(A).T@q,np.linalg.inv(A@H.T).T@H@q)
        n+=1
print(n,'scrambled primitive cells, 14 Bravais classes, independent Gemmi lattice bases and inverse transformations')
p=[10,10.01,9.99,90.005,90.01,90]
t=report('reduce','--cell',fmt(p))
assert t['info']['highest_metric_symmetry']=='cP'
assert t['data']['bravais_candidates'][0]['max_abs_strain']>0.0009
assert report('reduce','--cell',fmt(p),'--lattice-strain','0.00001')['info']['highest_metric_symmetry']!='cP'
# FCC lattice indexed in its rhombohedral primitive cell. Reindex real signed
# observations. Centring absences must remain empty after the transformation.
with tempfile.TemporaryDirectory() as folder:
    root=Path(folder)
    hkl=root/'fcc.hkl'
    indices=[(h,k,l)for h in range(-4,5) for k in range(-4,5)for l in range(-4,5) if h or k or l]
    basis=g.UnitCell(6,6,6,60,60,60)
    hkl.write_text(''.join('%4d%4d%4d%8.2f%8.2f\n'%(*h,round(72*basis.calculate_1_d2(h))-5,0.03)for h in indices)+'   0   0   0    0.00    0.00\n')
    base=['xprep',hkl,'--cell','6,6,6,60,60,60']
    result=report(*base)
    b=result['data']['bravais_candidates'][0]
    assert b['bravais']=='cF' and b['holohedry_test']['repeated_groups']>15
    assert b['holohedry_test']['Rint']<1e-8
    outdir=root/'new'
    x=report(*base,'--reindex',b['reindex'],'--out-dir',outdir)
    assert np.allclose(x['data']['cell'],[6*2**0.5]*3+[90]*3)
    assert x['info']['centering']=='F'
    parsed=np.genfromtxt(outdir/'data.hkl',delimiter=(4,4,4,8,8))[:-1]
    assert np.allclose(parsed[:,:3],np.asarray(indices)@np.array(b['hkl_left_matrix']).T)
    assert np.all((np.diff(parsed[:,:3],axis=1)%2)==0)
    print('FCC conventional indexing preserved',len(parsed),'reflections. Noise-sensitive strain selection passed.')
