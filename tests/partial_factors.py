"""Independent complex partial factors and their phase on a screw axis."""
from itertools import product
from pathlib import Path
import json
import subprocess
import sys
import tempfile
import gemmi
import numpy as np

exe = Path(sys.argv[1]).resolve()
backend = sys.argv[2] if len(sys.argv)>2 else 'cpu'

def run(*args):
    p = subprocess.run([exe,*args,'--fail-on','none','--json'],capture_output=True,text=True)
    assert not p.returncode,(p.stderr,p.stdout[:600])
    r = json.loads(p.stdout)['reports'][0]
    assert not r['error'],r['findings'][-1]
    return r['data']

def check(d,mode):
    sg = gemmi.SpaceGroup('P 1 21 1')
    ops = list(sg.operations())
    cell = gemmi.UnitCell(11.,12.,11.,90.,90.,90.)
    xyz = [[.11,.23,.31],[.19,.42,.53],[.15,.71,.64],[.46,.92,.49]]
    names = ['Br','Cu','N','C']
    model = d/'model.json'
    atoms = [dict(element=e,label=e+str(i+1),frac=p,u_iso=.025,f_prime=0.,f_double_prime=1.+i,
                  refine_xyz=False,refine_u=False) for i,(e,p) in enumerate(zip(names,xyz))]
    model.write_text(json.dumps(dict(schema_version=1,spacegroup=sg.hm,wavelength=.71073,atoms=atoms,
        cell=dict(zip(['a','b','c','alpha','beta','gamma'],cell.parameters)))))
    indices = np.array([v for v in product(range(-5,6),repeat=3)if any(v)and not sg.operations().is_systematically_absent(v)],np.int32)
    sin2 = cell.calculate_1_d2_array(indices)*.25
    ff = np.array([[gemmi.Element(el).it92.calculate_sf(t) for el in names]for t in sin2])
    ff = (ff+1j*np.arange(1,5))*np.exp(-8*np.pi**2*.025*sin2[:,None])
    def phase(H,X):
        return sum(np.exp(2j*np.pi*H@np.array([op.apply_to_xyz(p)for p in X]).T) for op in ops)
    def density(h):
        return phase(h,[[.418,.095,.756],[.036,.421,.173]])@np.array([5.276,1.779])
    k = .76 if mode!='fixed' else 1.
    u = .047 if mode=='scale-u' else 0.
    def power(h):
        f = (ff*phase(h,xyz)).sum(axis=1)
        return abs(f + k*np.exp(-8*np.pi**2*u*sin2)*density(h))**2
    fab = d/'test.fab'
    entries = {}
    for h,z in zip(indices,density(indices)):
        # Use the opposite of the lexicographically smallest representative.
        mates = [tuple(op.apply_to_hkl(h))for op in ops]
        if tuple(h)==max(mates+[tuple(-np.array(v)) for v in mates]):
            entries[tuple(h)] = z
    fab.write_text(''.join(f'{a} {b} {c} {z.real:.14g} {z.imag:.14g}\n' for (a,b,c),z in entries.items())+'0 0 0\ntrailing remarks\n')
    twin = mode!='scale'
    bare = .64*power(indices)+.36*power(indices[:,[2,1,0]]*[1,-1,1]) if twin else power(indices)
    t = .71073*np.sqrt(sin2)
    y = 1.13*bare/np.sqrt(1+.001*.017*.71073**3*bare/(2*t*np.sqrt(1-t*t)))
    obs = d/'in.hkl'
    obs.write_text(''.join(f'{a} {b} {c} {v:.13f} .92\n' for (a,b,c),v in zip(indices,y)))
    out = d/'fit'
    args = ['--hkl',obs,'--holdout','0.1','--backend',backend]
    if twin:args += ['--twin-law','l,-k,h','--strategy','multistart']
    val = run('refine',model,*args,'--extinction','fit','--solvent-factors',fab,'--solvent-fit',mode,'--out-dir',out)['decision']
    s = val['solvent_factors']
    assert val['converged'] and s['missing_work']==0 and s['table_orbits']==len(entries),val
    assert val['rank']==s['free_parameters']+int(twin)+2
    np.testing.assert_allclose([s['scale'],s['U_A2'],val['intensity_correction']['values'][0]],[k,u,.017],atol=4e-7)
    assert all(x>0. for x in s['standard_uncertainties'])
    if twin:np.testing.assert_allclose(val['domain_fractions'],[.64,.36],atol=4e-7)
    assert val['R1_free']<4e-7 and val['R1_work']<4e-7
    assert 'verify_mask_derived_from_work_only' in val['review_flags']
    assert len(gemmi.cif.read_file(str(out/'refined.cif')).sole_block().find_value('_shelx_fab_file'))>100
    again = run('inspect',out/'refined.cif','--hkl',obs)
    np.testing.assert_allclose([again['solvent_factors']['initial_scale'],again['solvent_factors']['initial_U_A2']],[k,u],atol=4e-7)
    print(backend,mode,'twin' if twin else 'single',s['scale'],s['U_A2'],'R_free',val['R1_free'])
for mode in ('fixed','scale','scale-u'):
    with tempfile.TemporaryDirectory() as t:
        check(Path(t),mode)
