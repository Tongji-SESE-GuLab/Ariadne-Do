"""Validate an origin-shifted index-two extension and its diffraction evidence."""
import itertools
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import gemmi as g
import numpy as np

exe=Path(sys.argv[1]).resolve()
cell=np.array([13.,19.,7.])
low=g.SpaceGroup('P 21 21 2')
high=g.SpaceGroup('P c c n')
rng=np.random.default_rng(8882)
def invoke(file,*args):
    p=subprocess.run([exe,'symmetry',file,'--full','--json','--fail-on','none',*args],capture_output=True,timeout=30,check=True)
    r=json.loads(p.stdout)['reports'][0]
    assert not r['error'],r['findings']
    return r

def body(sg):
    return f"""data_check
_cell_length_a 13
_cell_length_b 19
_cell_length_c 7
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_space_group_name_H-M_alt '{sg}'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_U_iso_or_equiv
"""

def test(root):
    source=root/'ordinary.cif'
    hkl=root/'measured.hkl'
    ys=[x for x in itertools.product(range(6),repeat=3)if any(x) and not low.operations().is_systematically_absent(x)]
    extra=[h for h in ys if high.operations().is_systematically_absent(h)]
    assert len(extra)>8
    hkl.write_text(''.join(f'{h} {k} {l} {12. if (h,k,l) in extra[:4] else -0.3} 1.0\n'for h,k,l in ys))
    for name,shift,dlt in [('P 21 21 2',[.5,.5,.5],[.30,.33,.07]),('P 1',[.45,.286,.197],[0.,0.,0.])]:
        design=body(name)
        for i,e in enumerate(['C','O','N','Br','Cl']):
            site=rng.uniform(.025,.475,size=3)
            other=(shift-site+np.array(dlt)/cell)%1
            for k,p in enumerate((site,other)):
                design+=f'{e}{2*i+k} {e} '+' '.join(f'{x:.12f}'for x in p)+' 0.03\n'
        source.write_text(design)
        r=invoke(source,'--hkl',hkl)
        v=r['data']['inversion_candidates'][0]
        assert v['IT_number']==(56 if name!='P 1' else 2),v
        assert 'PLAT111'in {x['code']for x in r['findings']}
        if name=='P 1':
            assert v['position_test']=='close' and v['max_A']<1.e-9
            assert v['extinction_test']['status']=='no_discriminating_measurements'
            continue
        assert v['position_test']=='pseudo' and abs(v['max_A']-np.linalg.norm(dlt))<1.e-10,v
        assert len(v['pairs'])==10
        iv=v['extinction_test']
        assert iv['new_absences_measured']==len(extra) and iv['above_5sigma']==4 and iv['status']=='strong_violations',iv
        p=np.array([.193,.281,.539])
        u=np.array(v['origin_shift_add_to_input'])
        target=np.array([op.apply_to_xyz(p+u)for op in high.operations()])
        for x in [p,np.asarray(shift)-p]:
            for op in low.operations():
                diff=target-(op.apply_to_xyz(x)+u)
                assert np.linalg.norm(diff-np.round(diff),axis=1).min()<1.e-10
        print(v['group'],'origin',u,'RMS',v['rms_A'],'new absences',len(extra),'strong',iv['above_5sigma'])
if __name__=='__main__':
    with tempfile.TemporaryDirectory()as tmp:test(Path(tmp))
