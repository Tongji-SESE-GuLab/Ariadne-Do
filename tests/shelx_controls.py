"""Check active record translation plus a rotating methyl fit and occupancy conservation."""
import itertools,json,subprocess,sys,tempfile
from pathlib import Path
import numpy as np,gemmi as g
exe=Path(sys.argv[1]).resolve()
backend=sys.argv[2] if len(sys.argv)>2 else 'cpu'
def run(*args):
    v=subprocess.run([exe,*args,"--json","--fail-on","none"],capture_output=True,text=True)
    assert not v.returncode,(v.stdout[:900],v.stderr[:300])
    doc=json.loads(v.stdout)['reports'][0]
    assert not doc['error'],doc['findings'][-2:]
    return doc
def read(p):return json.loads(p.read_text())
def bench(root,afix=137):
    f=root/'s.ins';obs=root/'data.hkl'
    initial=np.deg2rad(9.)
    true=np.deg2rad(31.3) if afix!=34 else initial
    length=.098 if afix==137 else .105
    center=np.array([.3,.4,.5])
    def hyd(phi,bond=length):return [center+np.array([1/3,np.sqrt(8)/3*np.cos(t),np.sqrt(8)/3*np.sin(t)])*bond for t in np.arange(3)*2*np.pi/3+phi]
    fixed=[(.15,.4,.5),tuple(center),(.21,.62,.32),(.8,.2,.56),(.9,.64,.77)]
    ins="""TITL rotating methyl
CELL 0.71073 10 10 10 90 90 90
LATT 1
SFAC C H O N S
FVAR 1.0 0.6
EADP O3 N3
EXYZ O3 N3
SADI 0.02 C1 H1A C1 H1B
DFIX 1.50 0.03 C2 C1
C2 1 .150 .40 .50 11 .030
C1 1 .300 .40 .50 11 .030
AFIX 137
"""
    ins=ins.replace("AFIX 137",f"AFIX {afix}")
    for z,p in zip("ABC",hyd(initial,.098)):ins+=f'H1{z} 2 {p[0]:.8f} {p[1]:.8f} {p[2]:.8f} 11 -1.5\n'
    ins+="""AFIX 0
PART 1
O3 3 .21 .62 .32 21 .035
PART 2
N3 4 .21 .62 .32 -21 .035
PART 0
S1 5 .80 .20 .56 11 .030
C4 1 .9 .64 .77 11 .030
HKLF 4
END
DFIX 0.3 0.01 C1 C2
"""
    f.write_text(ins)
    h=np.asarray([x for x in itertools.product(range(-6,7),repeat=3)if x>(0,0,0)])
    s2=(h*h).sum(axis=1)/400
    atoms=list(zip(['C','C','O','N','S','C','H','H','H'],[fixed[0],fixed[1],fixed[2],fixed[2],fixed[3],fixed[4],*hyd(true)],[1.,1.,.372,.628,1.,1.,1.,1.,1.],[.03,.03,.035,.035,.03,.03,.045,.045,.045]))
    model=run('prepare',f,'--hkl',Path(__file__).resolve().parents[1]/'examples'/'hklf4'/'data.hkl','--shelx-controls','--out-dir',root/'input')
    info=read(root/'input'/'model.json')
    offsets={e['element']:e['f_prime']+1j*e['f_double_prime']for e in info['atoms']}
    F=np.zeros(len(h),complex)
    for el,p,q,u in atoms:
        sf=np.array([g.Element(el).it92.calculate_sf(v) for v in s2])+offsets[el]
        F+=2*q*np.cos(2*np.pi*h@p)*np.exp(-8*np.pi**2*u*s2)*sf
    obs.write_text(''.join(f'{i} {j} {k} {y:.12f} 1.0\n' for (i,j,k),y in zip(h,abs(F)**2)))
    call=[f,'--hkl',obs,'--shelx-controls']
    a=run('inspect',*call)
    assert a['data']['decision']['status']=='ready',a['info']
    assert not a['data']['shelx_translation']['review']
    expected=23+int(afix==138)
    assert a['metrics']['parameters']==expected and a['metrics']['restraint_residuals']==2,a['metrics']
    out=root/'fit'
    r=run('refine',*call,'--backend',backend,'--out-dir',out)
    c=read(out/'result.json')
    assert c['success'] and c['jacobian_rank']==expected and c['metrics']['r1_all']<2e-6,r['data']['decision']
    x={i['label']:i for i in c['structure']['atoms']}
    np.testing.assert_allclose(x['O3']['frac'],x['N3']['frac'],atol=1e-12)
    np.testing.assert_allclose([x[v]['occupancy']for v in ['O3','N3']],[.372,.628],atol=2e-5)
    for a,t in zip('ABC',hyd(true)):
        np.testing.assert_allclose(x['H1'+a]['frac'],t,atol=2e-6)
        assert abs(x['H1'+a]['u_iso']-x['C1']['u_iso']*1.5)<1e-12
    # Restart from the fitted constrained model, with no INS instructions.
    initial_record=next(i for i in read(out/'constraints.json')if i['type']=='occupancy_variable')
    final_record=next(i for i in c['constraints']if i['type']=='occupancy_variable')
    assert initial_record['fraction']==.6 and abs(final_record['fraction']-x['O3']['occupancy'])<1e-12
    again=run('inspect',out/'refined.cif','--hkl',obs)
    assert again['data']['decision']['status']=='ready' and again['metrics']['parameters']==expected,again['info']
    fitted=g.cif.read_file(str(out/'refined.cif')).sole_block()
    assert dict(fitted.find('_atom_site_', ['label','disorder_group']))['N3']=='2'
    evidence=run('evidence',out,'--topic','instructions')['data']
    assert not evidence['review'] and len(evidence['translated'])==6,evidence
    params=dict(zip(c['parameter_names'],c['parameters']))
    if afix!=137:np.testing.assert_allclose(params['C1.bond_shift_A'],.07,atol=5e-6)
    print(backend,afix,'torsion increment (degrees)',np.rad2deg(params.get('C1.torsion_rad',0.)),'occ',x['O3']['occupancy'],'R1',c['metrics']['r1_all'])
if __name__=='__main__':
    for mode in (137,34,138):
        with tempfile.TemporaryDirectory()as t:bench(Path(t),mode)
