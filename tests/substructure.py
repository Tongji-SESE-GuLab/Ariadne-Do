"""Independent equations using complex amplitudes and Gemmi neutral factors."""
import numpy as np, gemmi, math,sys,subprocess,tempfile,json
from pathlib import Path
exe=Path(sys.argv[1]).resolve()
rng=np.random.default_rng(7391)
cell=gemmi.UnitCell(11.,14.,18.,83.,89.,97.)
indices=[(i,j,k)for i in range(1,6)for j in range(1,5)for k in range(1,5)]
fp=[(-6.,2.),(-10.,6.),(-2.,5.)]
truth={h:(rng.uniform(100,160),rng.uniform(1,9),rng.uniform(4,355))for h in indices}
def calc(h,energy,method,s):
    T,A,alpha=truth[h]
    real,imag=energy
    f=gemmi.Element('Se').it92.calculate_sf(cell.calculate_1_d2(h)/4)
    if method=='native':return T*T
    d=complex(real,imag)/f+int(method=='derivative')
    return abs(T*np.exp(1j*s*np.radians(alpha))+A*d)**2
def make(fn,energy,method):
    rows=['h,k,l,I,sigma']
    for h in indices:
        for s in [1,-1]:
            k=tuple(s*x for x in h)
            rows.append(','.join(map(str,[*k,calc(h,energy,method,s),1.])))
    fn.write_text('\n'.join(rows)+'\n')
def run(method,files,*args,fail=False):
    cmd=[exe,'substructure',files[0],'--method',method,'--cell',','.join(map(str,cell.parameters)),
         '--sg','P 1','--wavelength','0.9795','--marker','Se','--sites','3','--json','--common-scale']
    for f in files[1:]: cmd+=['--combine',f]
    p=subprocess.run([*cmd,*args],capture_output=True)
    assert p.returncode==(2 if fail else 0),(cmd,p.stderr[-400:],p.stdout[:450])
    if not fail:
        r=json.loads(p.stdout)['reports'][0]
        assert r['metrics']['estimated_families']==len(indices),r['metrics']
        return r
with tempfile.TemporaryDirectory()as root:
    d=Path(root)
    files=[d/f'mad{i}.csv' for i in range(3)]
    for f,e in zip(files,fp):make(f,e,'mad')
    nat,der=d/'ref.csv',d/'der.csv'
    make(nat,(0,0),'native')
    make(der,fp[1],'derivative')
    for method,paths,disp in [('mad',files[:2],fp[:2]),('mad',files,fp),('siras',[nat,der],fp[1:2]),('ripas',[nat,der],fp[1:2])]:
        r=run(method,paths,'--dispersion',';'.join('%g,%g'%v for v in disp))
        for v in r['data']['marker_factors']:
            T,A,alpha=truth[tuple(v['hkl'])]
            np.testing.assert_allclose(v['FA'],A,rtol=2e-6)
            np.testing.assert_allclose(v['FT'],T,rtol=2e-6)
            assert abs(v['alpha_deg']-alpha)<.0001 and v['sigma_alpha_deg']>0
            assert v['sigma_FA']>0 and v['chi_squared']<1e-7
        print(method,len(paths),'datasets, max amplitude error',max(abs(x['FA']-truth[tuple(x['hkl'])][1])for x in r['data']['marker_factors']),'alternate branches',r['metrics']['multiple_solutions'])
    run('mad',files[:2],'--dispersion','-6,2;-6,2',fail=True)
    for method in ['sir','rip','sad']:
        out=d/method
        r=run(method,[der] if method=='sad'else [nat,der],'--out-dir',out,'--target','shelx')
        assert (out/'marker_fa.ins').read_text().endswith('HKLF 3\nEND\n')
        assert all(len(line)==32 for line in (out/'marker_fa.hkl').read_text().splitlines())
        assert json.loads((out/'experiment.json').read_text())['formula']=='Se3'
        for v in r['data']['marker_factors']:
            h=tuple(v['hkl'])
            yp,yn=[calc(h,fp[1],'derivative',s)**.5 for s in [1,-1]]
            delta=(yp-yn)if method=='sad'else ((yp**2+yn**2)/2)**.5-truth[h][0]
            assert v['alpha_deg']==(90 if method=='sad'else 0)+180*(delta<0)
            assert abs(v['FA']-abs(delta))<1e-5
        back=subprocess.check_output([exe,'xprep',out/'reflections.json','--meta',out/'experiment.json','--json'])
        assert json.loads(back)['reports'][0]['metrics']['observations']==len(indices)
    r=run('sad',[der],'--local-scale','20')
    assert r['data']['local_scaling']['mean_neighbors']==20
    print('SAD signs and neighbours, SIR and RIP phase shifts, degenerate dispersion rejected, marker inputs and HKLF3 columns passed')

# A second file with an incompatible cell or space group must be rejected even
# if raw first-dataset geometry was supplied on the command line.
with tempfile.TemporaryDirectory() as root:
    a=Path(root)/"raw.csv"
    b=Path(root)/"sample.sca"
    make(a,fp[0],"native")
    for group,edge in [('P1',12),('P-1',11)]:
        b.write_text(f'1\n -987\n {edge} 14 18 83 89 97 {group}\n'+''.join('%4d%4d%4d%8.2f%8.2f\n'%(*h,5000,10)for h in indices))
        run("sir",[a,b],fail=True)
    print("incompatible second-dataset geometry rejected")
