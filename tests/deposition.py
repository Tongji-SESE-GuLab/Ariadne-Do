"""Recover a known inversion fraction after reindexing, relabelling and merging.

Intensities are evaluated independently in double precision. The two carbon
species deliberately use different four-Gaussian fits. No reference FCF enters.
"""
import csv
import itertools
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import gemmi
import numpy as np

EXE=Path(sys.argv[1]).resolve()
BACKEND=sys.argv[2] if len(sys.argv)>2 else 'cpu'

def invoke(*args,invalid=False):
    p=subprocess.run([EXE,*args,'--json','--fail-on','none'],capture_output=True,timeout=60)
    if invalid:
        assert p.returncode, (p.stdout[:400], p.stderr[:400])
        return
    assert not p.returncode,(p.stdout[:900],p.stderr[:400])
    report=json.loads(p.stdout)['reports'][0]
    assert not report['error'],report['findings'][-2:]
    return report['data']

def load(f):return json.loads(f.read_bytes())

def calc(h):
    s2=((h/[11.,12.,13.])**2).sum(axis=1)/4.
    def series(a,b,c):return np.exp(-s2[:,None]*np.array(b))@a+c
    form=[series([3.,1.,.6,.5],[22.,8.,.4,60.],.91)+.4+.13j,
          series([2.,.7,.5,.1],[19.,9.,.6,47.],.7)+.11+.04j,
          series([15.,9.,8.,1.],[1.5,9.,.3,20.],1.9)+.3+2.1j]
    phase=2j*np.pi*h@np.array([[.19,.36,.443],[.321,.203,.331],[.68,.52,.94]]).T
    def intensity(sign):
        return abs((np.exp(sign*phase)*np.array(form).T).sum(axis=1))**2*np.exp(-16.*np.pi**2*.025*s2)
    return 1.235*(.713*intensity(1)+.287*intensity(-1))

def check(d):
    hkl=np.array([h for h in itertools.product(range(-4,5),repeat=3) if any(h)])
    values=calc(hkl)
    lines=[f'{k} {l} {h} {y/2:.11f} 1.5' for (h,k,l),y in zip(hkl,values) for _ in range(2)]
    body="""data_fit
_cell_length_a 11
_cell_length_b 12
_cell_length_c 13
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_space_group_name_H-M_alt 'P 1'
_diffrn_radiation_wavelength 0.71073
_refine_ls_number_reflns 830
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_U_iso_or_equiv
C2 C 0.19 0.36 0.443 .025
C1 C2+ 0.321 0.203 0.331 .025
Br9 Br 0.68 0.52 0.94 .025
_shelx_res_file
;
TITL inversion
CELL .71073 11 12 13 90 90 90
LATT -1
SFAC C 3 22 1 8 .6 .4 .5 60 .91 .4 .13 11.5 .68 12.01
SFAC C2+ 2 19 .7 9 .5 .6 .1 47 .7 .11 .04 11.5 .68 12.01
SFAC Br 15 1.5 9 9 8 .3 1 20 1.9 0 1.1 =
  50 1.21 79.9
DISP $Br .3 2.1
UNIT 1 1 1
TWIN
BASF .12
MERG 2
FVAR 1
C1 1 11.19 10.36 10.443 11 10.025
C2 2 10.321 10.203 10.331 11 10.025
Br1 3 10.68 10.52 10.94 11 10.025
HKLF 4 2 0 0 1 1 0 0 0 1 0
END
REM R1 = 0.01 for 500 Fo > 4sig(Fo) and 0.02 for all 728 data
BASF .91
;
_shelx_hkl_file
;
"""+'\n'.join(lines)+"""
;
"""
    f=d/'deposit.cif'
    f.write_text(body)
    args=[f,'--shelx-controls','--shelx-reduction','--holdout','.13','--seed','55']
    job=d/'joint'
    report=invoke('refine',*args,'--backend',BACKEND,'--out-dir',job)
    dec=report['decision']
    assert dec['rank']==dec['parameters']==2 and dec['converged'],dec
    assert dec['R1_work']<1.e-7 and dec['R1_free']<1.e-7,dec
    assert abs(dec['domain_fractions'][1]-.287)<2.e-7,dec
    assert 'inconsistent_deposited_reflection_counts' in dec['review_flags']
    c=dec['reflection_counts']
    assert c['cif']==830 and c['res_R1'][0]['reflections']==728 and c['work']==dec['role_counts']['work']
    assert body.splitlines()[c['res_R1'][0]['line']-1].startswith('REM R1')
    assert report['manifest']['operation']['refine_fractions'] and not report['manifest']['operation']['requested_refine_fractions']
    names=invoke('evidence',job,'--topic','instructions')['renamed_sites']
    assert len(names)==3 and {x['record_label']:x['model_label'] for x in names}=={'Br1':'Br9','C1':'C2','C2':'C1'}
    hist=load(job/'measurement-history.json')
    assert hist['treatment']['input_rows']==len(lines) and hist['treatment']['output_groups']==len(hkl)
    assert len(hist['groups'])==len(hkl)
    family={}
    for item in hist['groups']:
        assert len(item['sources'])==2
        for src in item['sources']:
            raw=src['original']
            h,k,l=src['hkl']
            assert raw['hkl']==[k,l,h] and raw['intensity']*2==src['intensity'] and raw['sigma']==1.5
            assert family.setdefault(min((h,k,l),(-h,-k,-l)),item['role'])==item['role']
            assert lines[src['row']-2]==body.splitlines()[src['source_line']-1]
    assert set(family.values())=={'work','audit'}
    row=invoke('evidence',job,'--topic','observations','--group','2')['observation_evidence'][0]
    assert all('merged_index' in comp and 'source_line' not in comp for comp in row['components'])
    assert len(row['measurement_history']['sources'])==2 and row['measurement_history']['sources'][0]['original']
    for name in ['model.cif','refined.cif','analysis.cif']:
        b=gemmi.cif.read_file(str(job/name)).sole_block()
        assert set(map(gemmi.cif.as_string,b.find_values('_atom_type_scat_symbol')))=={'C','C2+','Br'}
        assert list(b.find_values('_atom_type_scat_cromer_mann_b3'))==['0.3','0.4','0.6']
    # The exact same objective must be recoverable directly from CIF,
    # using a fitted twin law and standard Cromer–Mann loop, without SFAC.
    m=d/'copy.hkl'
    m.write_text(''.join(f'{h} {k} {l} {y:.11f} 3\n' for (h,k,l),y in zip(hkl,values)))
    r=invoke('refine',job/'analysis.cif','--hkl',m,'--twin-law','inversion','--refine-fractions','--backend',BACKEND,'--out-dir',d/'copy')
    assert r['decision']['R1_work']<1e-7 and abs(r['decision']['domain_fractions'][1]-.287)<1.e-7
    f.write_text(body.replace('MERG 2','MERG 3'))
    invoke('inspect',*args,invalid=True)
    f.write_text(body.replace('C2 C 0.19','C2 C 0.51'))
    invoke('inspect',*args,invalid=True)
    print(BACKEND,'raw',len(lines),'work/audit',dec['role_counts'],'fraction',dec['domain_fractions'][1],'R1',dec['R1_work'],dec['R1_free'])
if __name__=='__main__':
    with tempfile.TemporaryDirectory() as tmp:check(Path(tmp))
