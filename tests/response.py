"""Independent EXTI and diffuse solvent tests on single and superimposed crystals."""
import csv, json, itertools, sys, tempfile, subprocess
from pathlib import Path
import numpy as np
import gemmi as g

exe=Path(sys.argv[1]).resolve()
backend=sys.argv[2] if len(sys.argv)>2 else 'cpu'

def call(*args):
    p=subprocess.run([exe,*args,'--json','--fail-on','none'],capture_output=True,text=True)
    assert p.returncode==0,(p.stdout[:500],p.stderr[:500])
    t=json.loads(p.stdout)['reports'][0]
    assert not t['error'],t['findings'][-1]
    return t

def check(d,law,twin):
    c=g.UnitCell(11.,11.,14.,90.,90.,90.)
    w=.71073
    labels=['Br','C','O','S','Cu']
    xyz=np.array([[.115,.234,.163],[.311,.201,.357],[.41,.49,.65],[.35,.185,.79],[.68,.572,.94]])
    dispersion=np.array([.3+2j,0,0,.2+.5j,-1+1.3j])
    atoms=[dict(element=e,label=e+str(i+1),frac=p.tolist(),u_iso=.025,f_prime=z.real,f_double_prime=z.imag,refine_xyz=False,refine_u=False)for i,(e,p,z)in enumerate(zip(labels,xyz,dispersion))]
    model=d/'model.json'
    model.write_text(json.dumps(dict(schema_version=1,spacegroup='P 1',wavelength=w,atoms=atoms,cell=dict(zip(['a','b','c','alpha','beta','gamma'],c.parameters)))))
    hkl=np.array([h for h in itertools.product(range(-5,6),repeat=3) if any(h)],np.int32)
    s2=c.calculate_1_d2_array(hkl)*.25
    sf=np.asarray([[g.Element(el).it92.calculate_sf(t)for el in labels]for t in s2])
    sf=(sf+dispersion)*np.exp(-8*np.pi**2*.025*s2[:,None])
    def F2(h):
        return abs((sf*np.exp(2j*np.pi*h@xyz.T)).sum(axis=1))**2
    bare=F2(hkl)
    if twin:bare=.64*bare+.36*F2(hkl[:,[1,0,2]]*[1,1,-1])
    t=w*np.sqrt(s2)
    arg=.001*w**3/(2*t*np.sqrt(1-t*t))
    if law=='extinction':
        target=[.0175]
        scale=1/np.sqrt(1+target[0]*arg*bare)
    else:
        target=[.34,1.53]
        scale=(1.-target[0]*np.exp(-8*np.pi**2*target[1]*s2))**2
    obs=d/'in.hkl'
    measured=1.13*bare*scale
    obs.write_text(''.join(f'{a} {b} {k} {v:.13f} 0.9\n'for (a,b,k),v in zip(hkl,measured)))
    out=d/'fit'
    opt=[model,'--hkl',obs,'--'+law,'fit','--holdout','0.12']
    if twin:opt+=['--twin-law','k,h,-l','--strategy','multistart']
    val=call('refine',*opt,'--backend',backend,'--out-dir',out)['data']['decision']
    assert val['converged'] and val['rank']==len(target)+1+int(twin),val
    fitted=val['intensity_correction']
    np.testing.assert_allclose(fitted['values'],target,rtol=2e-5,atol=3e-7)
    assert all(x>0. for x in fitted['standard_uncertainties'])
    if twin:np.testing.assert_allclose(val['domain_fractions'],[.64,.36],atol=5.e-7)
    assert val['R1_free']<3e-7 and val['R1_work']<3e-7
    rows=list(csv.DictReader((out/'observations.csv').open()))
    assert len(rows)==len(hkl)
    if not twin:
        b=g.cif.read_file(str(out/'refined.fcf')).sole_block()
        c=np.array([[float(v)for v in x]for x in b.find('_refln_', ['F_squared_calc','F_squared_meas','F_squared_sigma'])])
        np.testing.assert_allclose(c[:,0],1.13*bare,rtol=1.e-5,atol=.003)
        np.testing.assert_allclose(c[:,1]*scale,measured,rtol=1.e-6)
        np.testing.assert_allclose(c[:,2]*scale,.9,rtol=1.e-6)
        again=call('inspect',out/'refined.cif','--fcf',out/'refined.fcf')
        assert again['metrics']['parameters']==1 and not again['data']['intensity_correction']['applied']
        again=call('inspect',out/'refined.cif','--hkl',obs)
        assert again['metrics']['parameters']==len(target)+1
        np.testing.assert_allclose(again['data']['intensity_correction']['start'],fitted['values'])
    print(backend,law,('twin' if twin else 'single'),fitted['values'],'R_free',val['R1_free'])

for law,twin in itertools.product(['extinction','swat'],[False,True]):
    with tempfile.TemporaryDirectory()as td:check(Path(td),law,twin)
