"""Numerical checks of fully overlapped reciprocal laws, physical raw rows and the free split."""
import csv, json, itertools, sys, tempfile, subprocess
from pathlib import Path
import numpy as np
import gemmi as g
exe=Path(sys.argv[1]).resolve()
backend=sys.argv[2] if len(sys.argv)>2 else 'cpu'

def call(*args,error=False):
    p=subprocess.run([exe,*args,'--json','--fail-on','none'],capture_output=True,text=True)
    if error:
        assert p.returncode!=0,(p.stdout[:400],p.stderr[:400])
        return
    assert p.returncode==0,(p.stdout[:400],p.stderr[:400])
    t=json.loads(p.stdout)['reports'][0]
    assert not t['error'],t['findings'][-1]
    return t

def check(d,law,count,gen,frac):
    ops=[np.linalg.matrix_power(gen,j) for j in range(abs(count)//(2 if count<0 else 1))]
    if count<0:ops.extend([-x for x in ops])
    n=len(frac)
    cell=[11.2,11.2,17.3,90.,90.,90.]
    geom=g.UnitCell(*cell)
    labels=['Br','C','O','S','Cu']
    xyz=np.array([[.115,.234,.163],[.311,.201,.357],[.41,.49,.65],[.35,.185,.79],[.68,.572,.94]])
    hkl=np.array([h for h in itertools.product(range(-5,6),repeat=3) if any(h)])
    dispersion=np.array([.3+2j,0,0,.2+.5j,-1+1.3j])
    vals=np.asarray([dict(element=e,label=e+str(i+1),frac=p.tolist(),occupancy=1.,u_iso=.025,f_prime=z.real,f_double_prime=z.imag,refine_xyz=False,refine_u=False,refine_occupancy=False)for i,(e,p,z)in enumerate(zip(labels,xyz,dispersion))],object)
    m=dict(schema_version=1,spacegroup='P 1',wavelength=.71073,atoms=vals.tolist(),cell=dict(zip(['a','b','c','alpha','beta','gamma'],cell)))
    f=d/'model.json';f.write_text(json.dumps(m))
    h=d/'in.hkl'
    s2=((hkl/np.array(cell[:3]))**2).sum(axis=1)/4
    sf=np.array([[g.Element(el).it92.calculate_sf(t) for el in labels]for t in s2])
    sf=(sf+dispersion)*np.exp(-8*np.pi**2*.025*s2[:,None])
    Is=[abs((sf*np.exp(2j*np.pi*hkl@R.T@xyz.T)).sum(axis=1))**2 for R in ops]
    I=1.18*np.dot(frac,Is)
    h.write_text(''.join(f'{a} {b} {c} {y:.13f} 1.25\n' for (a,b,c),y in zip(hkl,I))+'0 0 0 0 0\n')
    out=d/'job'
    args=[f,'--hkl',h,'--twin-law',law,'--twin-domains',str(count),'--holdout','.11']
    v=call('inspect',*args)['data']
    assert v['decision']['status']=='ready' and v['decision']['next']['arguments']['hklf']==4,v['decision']
    assert v['fraction_profile']['design_rank']==n
    run=call('refine',*args,'--strategy','profile','--backend',backend,'--out-dir',out)
    stats=run['data']['decision']
    assert stats['rank']==n and stats['converged'],stats
    np.testing.assert_allclose(stats['domain_fractions'],frac,atol=5e-7)
    assert stats['R1_free']<2e-7 and stats['R1_work']<2e-7
    if law=='inversion':
        np.testing.assert_allclose(stats['inversion_fraction']['value'],frac[1],atol=5e-7)
        assert g.cif.read_file(str(out/'analysis.cif')).sole_block().find_value('_refine_ls_abs_structure_Flack')
    evidence=call('evidence',out,'--topic','orientation')['data']['twin_model']
    assert evidence['generated_indices'] and evidence['input_hklf']==4
    np.testing.assert_allclose(evidence['matrices'],ops)
    obs=list(csv.DictReader((out/'observations.csv').open()))
    assert len(obs)==len(hkl)
    fam={}
    for k,(row,idx)in enumerate(zip(obs,hkl)):
        assert all(int(n)==k+1 for n in row['input_rows'].split('|'))
        assert int(row['domain'])==1 and len(row['contributions'].split('|'))==n
        for R in ops:
            for sign in (1,-1):
                key=tuple(sign*R@idx)
                assert fam.setdefault(key,row['role'])==row['role']
    print(law,count,'measured',len(obs),'max fraction error',max(abs(np.array(stats['domain_fractions'])-frac)),'free',stats['R1_free'])
    if count==2:
        call('inspect',f,'--hkl',h,'--twin-law','h,k,l',error=True)
        call('inspect',f,'--hkl',h,'--twin-law','l,k,h',error=True)
        call('inspect',f,'--hkl',h,'--twin-law','k,h,-l','--twin-domains','3',error=True)
        res=d/'test.ins'
        res.write_text('TITL twin\nCELL 0.71073 11.2 11.2 17.3 90 90 90\nLATT -1\nSFAC C Br\nDISP Br .3 2\nTWIN\nBASF .17\nC1 1 .115 .234 .163 11 .025\nBr1 2 .311 .201 .357 11 .025\nHKLF 4\nEND\nBASF .88\n')
        data=call('inspect',res,'--hkl',h,'--twin-law','reported')['data']
        np.testing.assert_allclose(data['initial_domain_fractions'],[.83,.17])

for law,count,gen,frac in [
  ('inversion',2,-np.eye(3,dtype=int),[.76,.24]),
  ('-k,h,l',4,np.array([[0,-1,0],[1,0,0],[0,0,1]]),[.52,.28,.13,.07]),
  ('k,h,-l',-4,np.array([[0,1,0],[1,0,0],[0,0,-1]]),[.61,.18,.12,.09])]:
    with tempfile.TemporaryDirectory()as td:check(Path(td),law,count,gen,frac)
