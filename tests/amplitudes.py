"""Independent posterior moments by adaptive integration and Gemmi MTZ I/O."""
from pathlib import Path
import numpy as np
from scipy.integrate import quad
import gemmi,subprocess,json,tempfile,sys,math
exe=Path(sys.argv[1]).resolve()
def command(rows,*args,fail=False):
    table='h,k,l,I,sigma,role\n'+''.join(','.join(map(str,row))+'\n' for row in rows)
    p=subprocess.run([exe,'xprep','-','--cell','20,23,27,90,96,90','--fail-on','none',*args],
                     input=table.encode(),capture_output=True)
    assert p.returncode==(2 if fail else 0),(args,p.stdout[-500:],p.stderr[:300])
    if not fail and '--json' in args:return json.loads(p.stdout)['reports'][0]

def reference(i,sig,mu,cent):
    # Direct integral of the likelihood and the Wilson density in F.
    a=.5 if cent else 1.
    mode=max(i-a*sig**2/mu,0.)**.5
    def log(F):return -.5*((i-F*F)/sig)**2-a*F*F/mu
    def mean(f):
        return quad(lambda F:f(F)*(1 if cent else F)*math.exp(log(F)-log(mode)),
                    max(0.,mode**2-16*sig)**.5,(mode**2+16*sig)**.5,epsabs=2e-14,epsrel=2e-12,points=[mode],limit=128)[0]
    denom=mean(lambda f:1)
    F=mean(lambda f:f)/denom
    J=mean(lambda f:f*f)/denom
    return [F,(mean(lambda f:(f-F)**2)/denom)**.5,J,(mean(lambda f:(f*f-J)**2)/denom)**.5]
data=[[j,1,2,x,2,'work']for j,x in enumerate([-200,-70,-8,-1,0,1,5,10,21,25,32,56,100,500,9000],1)]
for sg in ['P 1','P -1']:
    r=command(data,'--sg',sg,'--amplitudes','--wilson-mean','14','--json')
    for row in r['data']['amplitudes']:
        assert row['centric']==(sg=='P -1')
        exp=reference(row['I'],row['sigma_I'],14,row['centric'])
        np.testing.assert_allclose([row[k] for k in ['F','sigma_F','J','sigma_J']],exp,rtol=8e-10)
        assert abs(row['J']-row['F']**2-row['sigma_F']**2)<2e-10
    assert r['metrics']['negative_merged_used']==4
print('30 French-Wilson posteriors, I/sigma = -100 to 4500, four moment checks per reflection')
# Centric rows in a non-centrosymmetric group and odd 0k0 absences.
r=command([[1,0,3,-1,1,'work'],[1,1,2,10,1,'work'],[0,1,0,10,1,'work'],[0,2,0,3,1,'work']],
          '--sg','P 21','--amplitudes','--wilson-mean','11','--json')
assert sorted((v['centric'],v['prior_mean'])for v in r['data']['amplitudes'])==[(False,11),(False,22),(True,11)]
pairs=[]
for n in range(1,20):
    for j in [1,-1]:
        for _ in range(4):
            pairs.append([j*n,j,0,40+j*(n-4),2,'work'])
pairs.extend([[2,1,3,111,1,'audit'],[-2,-1,-3,300,1,'audit']])
r=command(pairs,'--sg','1','--amplitudes','--json')
a=r['data']['anomalous']
assert a['paired']==a['independent_quartets']==19 and np.isclose(a['CC_anom_half'],1)
assert np.isclose(a['mean_abs_D_over_sigma_D'],np.mean(np.abs(np.arange(1,20)-4))*np.sqrt(2))
assert sum(v['paired'] for v in r['data']['anomalous_shells'])==19
assert np.allclose([s['prior_mean']for s in r['data']['amplitudes']],40)
with tempfile.TemporaryDirectory()as tmp:
    p=Path(tmp)/'amplitudes.mtz'
    command(pairs,'--amplitudes','-o',p)
    t=gemmi.read_mtz_file(str(p))
    assert t.column_labels()==['H','K','L','F(+)','SIGF(+)','F(-)','SIGF(-)','FreeR_flag']
    assert t.nreflections==20
    for h,k,l,fp,sd,fn,sn,flag in t.array:
        for sign,amp,unc in [(1,fp,sd),(-1,fn,sn)]:
            q=next(s for s in r['data']['amplitudes'] if (s['h'],s['k'],s['l'])==(sign*h,sign*k,sign*l))
            assert (flag==0)==(q['role']=='audit')
            np.testing.assert_allclose([amp,unc],[q['F'],q['sigma_F']],rtol=2e-7)
    t=command(pairs,'--amplitudes','--friedel','merge','--json')
    assert t['metrics']['amplitudes']==20 and t['data']['anomalous']==a
print('Epsilon, centric zones, anomalous shell CC, F(+)/F(-), flags and work-only shell prior passed')
