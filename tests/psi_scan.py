"""Independent design matrix for periodic scans and intact HKLF5 groups."""
from pathlib import Path
import numpy as np,json,tempfile,subprocess,sys

exe=Path(sys.argv[1]).resolve()
def call(settings,*args,fail=False):
    spec.write_text(json.dumps(settings))
    p=subprocess.run([exe,*args],capture_output=True,text=True)
    assert p.returncode==(2 if fail else 0),(p.stderr[:500],p.stdout[:250])
    return p.stdout

def terms(angle):
    t=np.radians(angle)
    return np.stack([np.cos(t),np.sin(t),np.cos(2*t),np.sin(2*t)],axis=-1)
beta=np.array([0.25,0.,0.15,0.])
def intensity(angle):return np.exp(terms(angle)@beta-.40)
def standard(offset,k):
    angles=np.arange(0,360,10)
    levels=k*intensity(angles+offset)
    return dict(psi_deg=angles.tolist(),intensity=levels.tolist(),sigma=(levels*.03).tolist(),offset_deg=offset)
with tempfile.TemporaryDirectory() as root:
    d=Path(root)
    spec=d/'psi.json'
    hkl=d/'overlap.hkl'
    hkl.write_text('1 0 1 -20 1 -1\n2 1 3 -20 1 2\n3 1 0 110 2 1\n2 1 2 35 3 2\n1 0 1 7 2 1\n')
    standards=[standard(0,800),standard(37,3700)]
    angles=[-60,300,359.9,-.1]
    cfg={'psi_scan':dict(standards=standards,harmonics=2,group_angles_deg=angles)}
    cmd=[hkl,'--psi-scan',spec,'--cell','9,10,11,90,90,90']
    data=json.loads(call(cfg,'absorption',*cmd,'--json'))['reports'][0]['data']
    cal=data['psi_calibration']
    np.testing.assert_allclose(cal['coefficients_cos_sin'],beta,atol=1e-12)
    x=np.vstack([terms(np.arange(0,360,10)+s['offset_deg'])for s in standards])
    x=np.column_stack([x,np.repeat(np.eye(2),36,axis=0)])
    cov=np.linalg.inv(x.T@x)[:4,:4]*.03**2
    np.testing.assert_allclose(cal['coefficient_covariance'],cov,atol=1e-14)
    np.testing.assert_allclose(cal['standard_peak_I'],[800,3700],rtol=1e-12)
    np.testing.assert_allclose([r['transmission']for r in data['transmission']],intensity(angles),rtol=1e-12)
    grad=terms(angles)-terms(0)
    var=np.diag(grad@cov@grad.T)
    np.testing.assert_allclose([r['sigma_T']for r in data['transmission']],intensity(angles)*np.sqrt(var),atol=1e-10)
    rows=call(cfg,'xprep',*cmd,'--format','hkl').splitlines()
    assert len(rows)==6
    for line,k,obs,sig in zip(rows,[0,0,1,2,3],[-20,-20,110,35,7],[1,1,2,3,2]):
        np.testing.assert_allclose([float(line[12:20]),float(line[20:28])],[obs/intensity(angles[k]),np.hypot(sig,obs*np.sqrt(var[k]))/intensity(angles[k])],rtol=1e-5)
    assert [int(row[28:32])for row in rows]==[-1,2,1,2,1,0]
    print('Two scale factors, 72 standard observations, periodicity and joint calibration covariance verified')
    cfg['psi_scan'].pop('group_angles_deg')
    cfg['psi_scan'].update(axis=[0,0,1],zero=[1,0,0])
    rays=[([1,0,0],[0,1,0]),([0,-1,0],[-1,0,0])]
    cfg['rays']=[dict(incident=i,diffracted=o)for i,o in rays]
    res=json.loads(call(cfg,'absorption',spec,'--json'))['reports'][0]['data']
    np.testing.assert_allclose([x['transmission']for x in res['transmission']],np.sqrt(intensity(180)*intensity(90)),rtol=1e-12)
    call(cfg,'absorption',*cmd,'--json',fail=True)
    cfg['psi_scan']['standards']=[dict(psi_deg=[1,181]*15,intensity=[120,150]*15)]
    call(cfg,'psi',spec,'--json',fail=True)
    print('HKLF5 grouping, beam reciprocity, count and rank checks verified')
