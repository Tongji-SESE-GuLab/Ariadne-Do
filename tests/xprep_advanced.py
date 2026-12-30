"""Numerical checks against known Cartesian scales, transfer of flags, expansion."""
from pathlib import Path
import subprocess,json,io,sys,tempfile,csv
import numpy as np
import gemmi
exe=Path(sys.argv[1]).resolve()
def run(rows,*args,cell=(12,14,17,79,101,105),sg="P 1",error=False):
    body="h,k,l,I,sigma,batch\n"+"".join(",".join(map(str,x))+"\n"for x in rows)
    cmd=[exe,"xprep","-","--cell",','.join(map(str,cell)),"--sg",sg,"--fail-on","none",*args]
    p=subprocess.run(cmd,input=body,capture_output=True,text=True)
    assert p.returncode==(2 if error else 0),(cmd,p.stdout[:500],p.stderr[:500])
    if not error:
        if "--format" in args:return list(csv.DictReader(io.StringIO(p.stdout)))
        return json.loads(p.stdout)['reports'][0]
    return p.stdout+p.stderr
rng=np.random.default_rng(5127)
hkl=np.array([(h,k,l)for h in range(1,7)for k in range(1,6)for l in range(1,5)])
for cell,sg,beta,terms in [
    ((12,14,17,79,101,105),'P 1',np.array([[1.1,-.3,.5],[-.3,-.5,.7],[.5,.7,2.1]]),6),
    ((12,14,17,90,90,90),'P 21 21 21',np.diag([-2.,3.,.4]),3),
    ((12,12,17,90,90,90),'P 4',np.diag([1.1,1.1,-.7]),2),
    ((12,12,12,90,90,90),'P m -3 m',np.eye(3)*-1.3,1)]:
    g=gemmi.SpaceGroup(sg)
    v=rng.uniform(200,600,len(hkl))
    q=hkl@np.array(gemmi.UnitCell(*cell).frac.mat)
    mult=2.3*np.exp(.5*np.einsum('ki,ij,kj->k',q,beta,q))
    data=[[*h,I,1.,1]for h,I in zip(hkl,v)]+[[*h,I/s,1./s,2]for h,I,s in zip(hkl,v,mult)]
    data.append([8,8,8,150.,1.,1])  # unique observation fixes the largest batch
    args=['--scale-batches','--scale-model','anisotropic']
    fit=run(data,*args,'--json',cell=cell,sg=sg)['data']['scales']
    ref=next(x for x in fit if not x['reference'])
    assert ref['tensor_terms']==terms
    np.testing.assert_allclose(ref['delta_B_cart_A2'],beta,atol=2e-7)
    assert abs(ref['I_scale']-2.3)<1e-8
    out=run(data,*args,'--format','csv',cell=cell,sg=sg)
    np.testing.assert_allclose([float(x['I']) for x in out],np.r_[v,v,150.],rtol=1e-7)
    np.testing.assert_allclose([float(x['sigma'])for x in out],1.,rtol=1e-7)
print('Anisotropic scale recovered 6, 3, 2 and 1 independent B terms and corrected both I and sigma')
# Estimate an injected uncertainty multiplier, excluding flag rows before fitting.
data=[[*h,100+e,1.,1]for h in hkl for e in rng.normal(0,2.,30)]
with tempfile.TemporaryDirectory()as tmp:
    root=Path(tmp)
    mtz=gemmi.Mtz(with_base=True)
    mtz.spacegroup=gemmi.SpaceGroup('P 1')
    mtz.set_cell_for_all(gemmi.UnitCell(12,14,17,79,101,105))
    mtz.add_dataset("free")
    mtz.add_column("FreeR_flag","I")
    mask=(np.arange(len(hkl))%10==0)
    mtz.set_data(np.column_stack((-hkl,~mask)).astype('f'))
    mtz.write_to_file(str(root/'flags.mtz'))
    args=['--free-from',root/'flags.mtz','--normalize-sigmas','--json']
    r=run(data,*args)
    assert r['data']['flag_transfer']['marked_rows']==12*30
    assert abs(r['metrics']['sigma_multiplier']-2.)<.11
    for i,v in enumerate(data):
        if mask[i//30]:v[3]*=1e3
    u=run(data,*args)
    assert u['data']['sigma_normalization']==r['data']['sigma_normalization']
    a=root/'flag.csv';a.write_text("h,k,l,role\n1,1,1,audit\n-1,-1,-1,work\n")
    assert 'conflicting' in run(data,'--free-from',a,'--json',error=True)
    a.write_text("h,k,l,role\n-1,-1,-1,audit\n")
    x=run(data,'--free-from',a,'--json')
    assert x['data']['partition']['counts']['audit']==30
    # A single family with exact repeats and equivalents.
    rows=[[1,2,3,10,1,1],[1,2,3,12,1,1],[-1,2,-3,11,1,1],[0,2,0,42,1,1]]
    p=dict(cell=[10,11,12,90,117,90],sg='P 21')
    assert len(run(rows,'--merge-identical','--format','csv',**p))==3
    assert len(run(rows,'--merge','--format','csv',**p))==2
    expanded=run(rows,'--expand-reflections','--json','--out-dir',root/'p1',**p)
    assert expanded['data']['expansion']['P1_rows']==3
    assert json.loads((root/'p1'/'experiment.json').read_text())['sg']=='P 1'
print('Free-set MTZ and CSV propagation, withheld noise, robust sigma adjustment, exact and symmetry merging, P1 expansion passed')
