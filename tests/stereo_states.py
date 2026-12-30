"""Mutually exclusive tetrahedral ligands and a shared N···H···N direction."""
from pathlib import Path
import argparse
import json
import subprocess
import math

def calculate(exe,path,text=None):
    p = subprocess.run([exe,'stereo',path,'--json','--fail-on','none'],
                       text=True,input=text,capture_output=True,check=True)
    r=json.loads(p.stdout)['reports'][0]
    assert not r['error'],r
    d=r['data']
    return ({x['atom']:x for x in d['stereocentres']},
            {x['atom']:x for x in d.get('stereocentre_alternatives',[])})

def model(a,b,flip=True,remote=False):
    lines="""data_components
_cell_length_a 20
_cell_length_b 20
_cell_length_c 20
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_space_group_name_H-M_alt 'P 1'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
_atom_site_disorder_assembly
_atom_site_disorder_group
C1 C 0.97 0.5 0.5 1 . .
"""
    for suffix,occ,group,mirror in [('A',a,1,1),('B',b,2,-1 if flip else 1)]:
        for name,d,(x,y,z) in [('I',2.12,(1,1,1)),('Br',1.93,(1,-1,-1)),('Cl',1.78,(-1,1,-1)),('F',1.38,(-1,-1,1))]:
            v=d/(20*math.sqrt(3))
            lines+=f'{name}{suffix} {name} {(0.97+mirror*x*v)%1} {0.5+y*v} {0.5+z*v} {occ} A {group}\n'
    if remote:
        for assembly in range(12):
            for group in [1,2]:
                lines+=f'He{assembly}_{group} He {0.1+0.06*assembly} 0.105 0.088 0.5 S{assembly} {group}\n'
    return lines

def verify(exe):
    for a,b,expected in [(.84,.16,'S'),(.16,.84,'R'),(.5,.5,None),(.61,.21,None)]:
        selected,variants=calculate(exe,'-',model(a,b,remote=True))
        assert selected.get('C1',{}).get('descriptor')==expected
        state=variants['C1']
        assert not state['invariant']
        assert [x['result']['descriptor'] for x in state['states']]==['S','R']
        for row in state['states']:
            assert len(row['selection'])==1 and row['selection'][0]['assembly']=='A'
            assert any(any(v['translation'])for v in row['result']['priority_order'])
            assert row['occupancies_resolved']==(abs(1-a-b)<1e-6)
    v,alt=calculate(exe,'-',model(.5,.5,flip=False))
    assert alt['C1']['invariant'] and v['C1']['descriptor']=='S'
    print('Periodic alternatives, equal populations, inconsistent sums, remote assemblies and invariant priorities passed')

def public(exe,inputs):
    c,v=calculate(exe,inputs/'PMC6944077.cif')
    assert {k:x['descriptor']for k,x in c.items()}=={'C1':'S','N4':'S','C8':'R'}
    assert set(v)=={'C1','N4','C8',"C8'"}
    assert v['C1']['invariant'] and v['N4']['invariant']
    bridge=c['N4']['shared_proton_direction']
    assert bridge['h']['atom']=='H4N' and abs(bridge['AH_A']-1.308)<.001
    assert v["C8'"]['states'][1]['result']['descriptor']=='R'
    assert v["C8'"]['states'][0]['result'] is None
    print("PMC6944077 confirmed C1=S, N4=S with 1.308 Å bridge, C8=R and alternative C8'=R")

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('exe',type=Path)
    p.add_argument('--inputs',type=Path)
    args=p.parse_args()
    verify(args.exe)
    if args.inputs:
        public(args.exe,args.inputs)
