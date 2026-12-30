"""Compare work-only paired scores, Miller-shell assignment and cell contents."""
import json,sys,subprocess,tempfile
from pathlib import Path
import numpy as np,gemmi
exe=Path(sys.argv[1]).resolve()
def run(*args,bad=False):
    p=subprocess.run([exe,'xprep',f,'--cell','10,10,10,90,90,90','--sg','P 1',*args],capture_output=True,text=True)
    assert p.returncode==(2 if bad else 0),(p.stdout[:600],p.stderr[:300])
    if not bad and '--json' in args:return json.loads(p.stdout)['reports'][0]
head='h,k,l,I,sigma,batch,role\n'
x=np.array([5.,22,15,-4,20,4,31,7])
y=np.array([13.,40,27,-10,41,9,65,17])
def csv(values,batch,mask=None):
    return ''.join(f'{i+1},0,0,{v},1,{batch},{"audit" if mask==i else "work"}\n'for i,v in enumerate(values))
with tempfile.TemporaryDirectory()as root:
    d=Path(root)
    f=d/'a.csv';f.write_text(head+csv(x,1)+csv(y,2))
    t=d/'b.csv';t.write_text(head+csv(x*2,1,mask=2))
    args=['--batch-stats','--d-shells','5,2.5','--correlate',t,'--json','--formula','Na Cl','--z','4','--density','.398','--wavelength','.71073']
    r=run(*args);data=r['data'];metrics=r['metrics']
    assert len(data['resolution_shells'])==len(data['anomalous_shells'])==3
    assert [v['n'] for v in data['resolution_shells']]==[2,4,10]
    assert sum(v['common']for v in data['dataset_shells'])==7
    def check(row,j,k):
        assert row['common']==len(j)
        np.testing.assert_allclose(row['CC_I'],np.corrcoef(j,k)[0,1])
        np.testing.assert_allclose(row['R_iso'],2*np.abs(j-k).sum()/(abs(j).sum()+abs(k).sum()))
        np.testing.assert_allclose(row['least_squares_right_to_left'],(j@k)/(k@k))
    check(data['batch_correlations'][0],x,y)
    check(data['dataset_correlations'][0],np.delete((x+y)/2,2),np.delete(x*2,2))
    assert data['Z_candidates'][0]['Z']==4
    assert metrics['F000_neutral']==112 and metrics['Z_prime']==4
    np.testing.assert_allclose(metrics['formula_density_g_cm3'],4*(22.98977+35.453)/602.214076,rtol=5e-5)
    assert metrics['mu_photo_mm_inverse']>0
    run('--json','--d-shells','3,4',bad=True)
    run('--json','--d-shells','4,2,1',bad=True)
    target=d/'label.mtz'
    run('--merge','--dataset-name','Delta1','-o',target)
    assert gemmi.read_mtz_file(str(target)).datasets[1].dataset_name=='Delta1'
    print('Work-only pairs, per-batch CC and Riso, exact shell boundaries, MTZ label and neutral F(000) passed')
