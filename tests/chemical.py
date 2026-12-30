"""Independent verification with AriadneXL 0.8 and a real diffraction set."""
import json,sys,subprocess,tempfile
from pathlib import Path
import numpy as np
from ariadne_xtal import __version__
from ariadne_xtal.model import Structure
from ariadne_xtal.restraints import restraint_residuals

exe=Path(sys.argv[1]).resolve()
backend=sys.argv[2] if len(sys.argv)>2 else 'cpu'
case=Path(__file__).resolve().parents[1]/'examples'/'hklf4'

def invoke(*args,err=False):
    p=subprocess.run([exe,*args,'--fail-on','none','--json'],capture_output=True,text=True)
    if err:
        assert p.returncode,(p.stdout[:500],p.stderr[:300])
        return
    assert not p.returncode,(p.stdout[:500],p.stderr[:300])
    v=json.loads(p.stdout)['reports'][0]
    assert not v['error'],v['findings'][-1]
    return v['data']

def read(p):
    return json.loads(p.read_text())

def covariance(job):
    v=read(job/'covariance.json')
    n=len(v['parameters'])
    M=np.zeros((n,n))
    M[np.tril_indices(n)]=v['lower']
    M+=np.tril(M,-1).T
    return v['parameters'].index,M

with tempfile.TemporaryDirectory()as t:
    root=Path(t)
    rr=root/'restraints.json'
    model=case/'model.cif'
    base=[model,'--hkl',case/'data.hkl']
    v=[
      {'type':'distance','atoms':['C1','N1'],'target':1.32,'sigma':0.06},
      {'type':'angle','atoms':['N1','C1',{'label':'S1','symop':'x,-y+1/2,z+1/2','translation':[0,0,-1]}],'target':120,'sigma':4},
      {'type':'similar_distance','pairs':[['C1','N1'],['C2','N3'],['N2','N3']],'sigma':0.075},
      {'type':'planarity','atoms':['N1','C1','C2','N3','N2'],'sigma':0.07},
      {'type':'adp_similarity','atoms':['C1',{'label':'N2','symop':'-x,y+1/2,-z+1/2'}],'sigma':0.04},
      {'type':'rigid_bond','atoms':['Br1','C2'],'sigma':0.01},
      {'type':'adp_isotropy','atoms':['S1'],'sigma':0.02}]
    rr.write_text(json.dumps(v))
    ins=invoke('inspect',*base,'--restraints',rr)
    assert ins['decision']['status']=='ready',ins
    job=root/'regularized'
    r=invoke('refine',*base,'--restraints',rr,'--backend',backend,'--out-dir',job)
    ref=read(job/'result.json')
    ctrl=read(job/'chemical.json')
    assert r['decision']['converged'] and ctrl['rank']==ctrl['diffraction_rank']==64,ctrl
    assert abs(ctrl['total']-ctrl['diffraction_chi_squared']-ctrl['restraint_statistics']['chi_squared'])<1e-7
    again=invoke('evidence',job,'--topic','chemical')['chemical']
    assert again['rank']==ctrl['rank'] and again['schema']==ctrl['schema']
    assert abs(again['total']-ctrl['total'])<1e-9
    for a,b in zip(again['restraint_statistics']['items'],ctrl['restraint_statistics']['items'],strict=True):
        np.testing.assert_allclose(a['residuals'],b['residuals'],rtol=3e-16,atol=0.)
    errors=[]
    for p,st in [(job/'model.json',ins['initial_restraints']),(job/'refined.json',ctrl['restraint_statistics'])]:
        m=Structure.from_dict(read(p))
        expected=restraint_residuals(m,v)
        native=np.array([x for item in st['items'] for x in item['residuals']])
        err=np.max(np.abs(expected-native))
        assert err<5e-10,(err,expected,native)
        errors.append(float(err))
    # Check analytical physical covariance in one H-bearing model with
    # a shared U, a riding hydrogen and complementary occupancies.
    j=read(job/'refined.json')
    m=root/'extended.json'
    raised=root/'controls.json'
    copy=j['atoms'][-1].copy()
    copy.update(label='O7',element='O',occupancy=0.4,refine_occupancy=True)
    j['atoms'][-1].update(occupancy=0.6,refine_occupancy=True)
    j['atoms'].append(copy)
    h=dict(j['atoms'][0],label='H8',element='H',u_aniso=None,u_iso=0.05,f_prime=0.,f_double_prime=0.)
    h['frac']=(np.array(j['atoms'][-2]['frac'])+[0.03,-0.13,0.05]).tolist()
    j['atoms'].append(h)
    m.write_text(json.dumps(j))
    controls=[{'type':k,'atoms':['C2','O7']} for k in ['equal_xyz','equal_adp','occupancy_sum']]
    controls.append({'type':'riding','atoms':['C2','H8'],'factor':1.35})
    raised.write_text(json.dumps(controls))
    limited=root/'options.json'
    limited.write_text(json.dumps({'max_nfev':1}))
    call=[m,'--hkl',case/'data.hkl','--constraints',raised,'--options',limited]
    out=root/'linked'
    invoke('refine',*call,'--backend',backend,'--out-dir',out)
    res=read(out/'result.json')
    assert res['jacobian_rank']==res['n_parameters']==65,res['jacobian_rank']
    k,C=covariance(out)
    assert abs(C[k('O7.occupancy'),k('C2.occupancy')]+C[k('C2.occupancy'),k('C2.occupancy')])<1e-12
    for name in ['x','y','z','U11_cart','U23_cart']:
        np.testing.assert_allclose(C[k('O7.'+name)],C[k('C2.'+name)],rtol=1e-10,atol=1e-17)
        if len(name)==1:np.testing.assert_allclose(C[k('H8.'+name)],C[k('C2.'+name)],rtol=1e-10,atol=1e-17)
    np.testing.assert_allclose(C[k('H8.Uiso')],1.35*sum(C[k(f'C2.U{z}{z}_cart')] for z in (1,2,3))/3,rtol=1e-8,atol=1e-15)
    for wrong in [[dict(controls[2],target=.95)],controls+[{'type':'equal_occupancy','atoms':['C2','O7']}]]:
        raised.write_text(json.dumps(wrong))
        invoke('refine',*call,'--backend','auto','--out-dir',root/'invalid',err=True)
        assert not (root/'invalid').exists()
    for wrong in [dict(v[0],sigma=0.),dict(v[1],atoms=['C1','C2',{'label':'N3','symop':'-x,y,z'}])]:
        rr.write_text(json.dumps([wrong]))
        invoke('refine',*base,'--restraints',rr,'--backend','auto','--out-dir',root/'invalid',err=True)
    print(json.dumps({'reference':'AriadneXL '+__version__,'backend':backend,'restraint_types':len(v),'pseudo_observations':len(expected),'max_abs_normalized_residual_error':max(errors),'joint_diffraction_rank':ctrl['diffraction_rank'],'linked_rank':res['jacobian_rank'],'invalid_controls_rejected':4}))
