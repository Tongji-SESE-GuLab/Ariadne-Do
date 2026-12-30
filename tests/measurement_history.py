"""Original row identity through active HKL filters, scaling and protected sets."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import math

exe=Path(sys.argv[1]).resolve()
case=Path(__file__).resolve().parents[1]/"examples"/"hklf4"

def call(*args):
    p=subprocess.run([exe,*args,'--json','--fail-on','none'],capture_output=True,timeout=45)
    assert p.returncode==0,(p.stdout[:600],p.stderr[:600])
    r=json.loads(p.stdout)['reports'][0]
    assert not r['error'],r['findings'][-1]
    return r

def load(p):return json.loads(p.read_bytes())

def reflection(l):
    return [int(l[i:i+4])for i in (0,4,8)]+[float(l[i:i+8])for i in (12,20)]

base=[reflection(l)for l in (case/'data.hkl').read_text().splitlines()if l.strip()]
base=[r for r in base if any(r[:3])]
assert len(base)==1012
# Force very negative observations into both sets. The archived merged
# test file already has a significance threshold applied.
for i in range(12,len(base),11):
    base[i][3]=-8*base[i][4]
with tempfile.TemporaryDirectory()as tmp:
    d=Path(tmp)
    first,second=d/'first.hkl',d/'second.hkl'
    a=[(0,1,0,0,0)]+base
    b=[(0,3,0,1,0),(0,5,0,2,0)]+[(-h,-k,-l,y*2,s*2)for h,k,l,y,s in base]
    for entries,path in [(a,first),(b,second)]:
        path.write_text(''.join(f'{h} {k} {l} {y:.8g} {s:.8g}\n'for h,k,l,y,s in entries))
    inspect=call('inspect',case/'model.cif','--hkl',first,'--omit-absent')
    assert inspect['data']['decision']['status']=='ready',inspect['data']['decision']
    assert inspect['data']['measurement_treatment']['skipped_groups']==1
    c=d/'active.cif'
    controls='\n_shelx_res_file\n;\nMERG 2\nOMIT -2 180\nOMIT 2 0 0\nOMIT 97 45 38\nHKLF 4\nOMIT 1 0 0\n;\n'
    c.write_text((case/'model.cif').read_text()+controls)
    out=d/'combined'
    r=call('refine',c,'--hkl',first,'--combine',second,'--shelx-reduction','--scale-batches',
           '--holdout','0.12','--seed','63','--out-dir',out)
    data=load(out/'measurement-history.json')
    z=data['treatment']
    assert z['input_rows']==2027 and z['output_groups']==1012 and z['skipped_groups']==3,z
    assert z['unmatched_omit_indices']==[[97,45,38]]
    assert 'unmatched_omit_indices' in r['data']['decision']['review_flags']
    assert [Path(x).name for x in z['datasets']]==[first.name,second.name],z
    changed=0
    count={k:0 for k in ('audit','work','excluded')}
    for g in data['groups']:
        count[g['role']]+=1
        assert len(g['sources'])==2
        for j,src in enumerate(g['sources']):
            old=src['before_scaling']
            assert old['dataset']==j and src['source_line']==old['source_line']
            h,k,l,y,s=[a,b][j][old['source_line']-1]
            assert [h,k,l]==src['hkl']
            assert math.isclose(y,old['intensity'],rel_tol=1e-7)
            assert math.isclose(s,old['sigma'],rel_tol=1e-7)
            assert math.isclose(y/(j+1),src['intensity'],rel_tol=2e-7)
            assert math.isclose(s/(j+1),src['sigma'],rel_tol=2e-7)
        assert math.isclose(g['mean'],g['sources'][0]['intensity'],rel_tol=2e-7)
        assert math.isclose(g['sigma'],g['sources'][0]['sigma']/math.sqrt(2),rel_tol=2e-7)
        y=g['mean'] if g['role']!='work' else max(g['mean'],-g['sigma'])
        changed+=y!=g['mean']
        assert math.isclose(g['used_intensity'],y)
    assert count=={'audit':121,'work':890,'excluded':1},count
    assert any(g['role']=='audit' and g['used_intensity']<-6*g['sigma'] for g in data['groups'])
    assert changed==z['threshold_replaced'] and changed>0,z
    q=call('evidence',out,'--topic','observations','--reflection','1,0,0')['data']['observation_evidence']
    assert len(q)==1 and len(q[0]['measurement_history']['sources'])==2
    print('Two-file scale, systematic absences, whole-orbit OMIT and raw source attribution',count,changed)

    # A rejected outlier remains locatable in the lineage, even when its
    # removal precedes orbit merging and shifts all subsequent row numbers.
    f=d/'extra.hkl'
    unscaled='1 0 0 100000 1\n'+''.join(f'{h} {k} {l} {y:.8g} {s:.8g}\n'for h,k,l,y,s in base for _ in range(3))
    f.write_text(unscaled)
    q=call('prepare',case/'model.cif','--hkl',f,'--merge','--reject-sigma','6','--out-dir',d/'clipped')
    trace=load(d/'clipped'/'measurement-history.json')
    assert trace['treatment']['input_rows']==3037
    assert trace['skipped'][0]['reason']=='scale_outlier'
    assert trace['skipped'][0]['readings'][0]['before_scaling']['source_line']==1
    for g in trace['groups']:
        assert len(g['sources'])==3
        for src in g['sources']:
            assert float(unscaled.splitlines()[src['source_line']-1].split()[3])==src['intensity']
    print('Rejected reading and 3,036 retained readings mapped back to their source lines')
