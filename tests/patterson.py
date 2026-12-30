"""Model-free Fourier amplitudes, self-rotation and reciprocal sections."""
import csv,io,itertools,sys,tempfile,json,subprocess,xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
import gemmi
exe=Path(sys.argv[1]).resolve()
def run(cmd,*args,bad=False):
    p=subprocess.run([exe,cmd,file,'--cell','16,16,16,90,90,90','--sg','P 1',*args],capture_output=True,text=True)
    assert p.returncode==(2 if bad else 0),(cmd,args,p.stderr[:350],p.stdout[:420])
    return p.stdout
def report(cmd,*args):return json.loads(run(cmd,*args,'--json'))['reports'][0]
with tempfile.TemporaryDirectory() as path:
    d=Path(path)
    file=d/'patterson.csv'
    # C2 around Z. Distinct energies, a sharp 3 A vector and no mirror in XY.
    sites=np.array([[1.5,0.0,0.8],[0.6,2.7,-1.7],[2.45,-0.6,2.6],[1.15,2.11,1.31]])
    xyz=np.vstack([sites,sites*[-1,-1,1]])/16
    h=np.array([p for p in itertools.product(range(-12,13),repeat=3)if p>(0,0,0) and np.dot(p,p)<=144])
    I=np.abs(np.exp(2j*np.pi*h@xyz.T)@np.tile([17,12,10,7],2))**2
    file.write_text('h,k,l,I,sigma\n'+''.join('%d,%d,%d,%.12f,1\n'%(*p,v) for p,v in zip(h,I)))
    ccp4=d/'p.map'
    r=report('patterson','--map',ccp4)
    g=np.array(gemmi.read_ccp4_map(str(ccp4),setup=True).grid,copy=True)
    calc=np.zeros_like(g,dtype=float)
    calc[tuple(h.T)]=I/4096
    calc[tuple(-h.T)]=I/4096
    ref=np.fft.fftn(calc).real
    err=np.max(abs(g-ref))/np.max(abs(ref))
    np.testing.assert_allclose(r['metrics']['map_origin'],np.sum(I)*2/4096,rtol=1e-11)
    assert err<7e-8,err
    print('Gemmi / NumPy Patterson',g.shape,len(h),'families, maximum error / peak',err)
    assert any(np.linalg.norm(np.abs(row['vector_cartesian_A'])-[3,0,0])<.1 for row in r['data']['patterson_peaks'])
    rot=report('rotation','--angular-step','8','--radius','6','--samples','200','--top','6')
    peak=rot['data']['rotation_peaks'][0]
    np.testing.assert_allclose(peak['axis_cartesian'],[0,0,1],atol=1e-7)
    assert peak['CC']>0.9999999999 and not peak['crystallographic'],peak
    print('Twofold axis',peak['axis_cartesian'],'CC',peak['CC'])
    assert report('patterson','--holdout','0.1')['metrics']['work_families']<len(h)
    for cmd in ['rotation','reciprocal','powder','patterson']:
        body=run(cmd,'--format','svg','--samples','63')
        assert ET.fromstring(body).tag.endswith('svg')
        if len(sys.argv)>2:(Path(sys.argv[2])/f'{cmd}.svg').write_text(body)
    for cmd,field in [('rotation','CC'),('powder','relative_intensity'),('patterson','density')]:
        data=list(csv.DictReader(io.StringIO(run(cmd,'--format','csv','--samples','31'))))
        assert len(data)>2 and all(np.isfinite(float(x[field]))for x in data)
    r=report('reciprocal','--layer','-1')
    layer=r['data']['reciprocal_slice']
    assert len(layer)==sum(h[:,2]==-1) and all(p['hkl'][2]==-1 for p in layer)
    run('rotation','--angular-step','0',bad=True)
    run('patterson','--map-selection','validation',bad=True)
    run('rotation','--inner-radius','4',bad=True)
    print(len(layer),'raw spots in l = -1, SVG and CSV verified')
