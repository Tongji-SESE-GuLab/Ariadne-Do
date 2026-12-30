"""Known molecular mappings including an atom across the cell boundary."""
import json
from pathlib import Path
import subprocess
import sys
import numpy as np

exe = Path(sys.argv[1]).resolve()

def run(cif,*args):
    return json.loads(subprocess.check_output([exe, *args, "-", "--json"], input=cif.encode()))["reports"][0]

def crystal(extra,sg="P 1"):
    return f"""data_pair
_cell_length_a 30
_cell_length_b 30
_cell_length_c 30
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
""" + extra

tetra = np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3)
pos = np.vstack([np.zeros(3),tetra*np.array([[2.12],[1.92],[1.78],[1.38]])])
elements = ("C","I","Br","Cl","F")
def site_text(xyz, key, order, wrap=False):
    s = ""
    for i in order:
        name=elements[i]
        p=xyz[i]/30.
        if wrap:p%=1.
        s+=f"{name}{key} {name} "+ " ".join(f"{v:.12f}" for v in p)+"\n"
    return s
def case(matrix,category):
    a = pos + [0.25,4,6]
    b = pos @ matrix.T+[15.25,19,21]
    cif = crystal(site_text(a,1,range(5),True)+site_text(b,2,[3,2,4,1,0]))
    ncs=run(cif,"nonsym")
    stats=ncs["metrics"]
    assert stats["independent_molecules"]==2 and stats["nonsym_pairs"]==1
    first=ncs["data"]["residues"][0]
    assert np.allclose(first["centroid"],a.mean(axis=0)/30)
    fit=next(f for f in ncs["data"]["molecular_fits"] if not f["internal"])["fits"][0]
    assert fit["classification"]==category and fit["max_A"]<1e-8,fit
    assert np.allclose(fit["cartesian_rotation"],matrix)
    assert np.allclose(fit["translation_A"],b[0]-matrix@a[0])
    assert len(fit["correspondence"])==5
    assert fit["proper_rotation"]==(np.linalg.det(matrix)>0)
    hands=[v["descriptor"] for v in run(cif,"stereo")["data"]["stereocentres"]]
    assert (hands[0]==hands[1])==fit["proper_rotation"]
    return cif

case(np.eye(3),"pseudotranslation")
case(np.diag([-1,1,1]),"noncrystallographic symmetry")
t=0.713
case(np.array([[np.cos(t),-np.sin(t),0],[np.sin(t),np.cos(t),0],[0,0,1]]),"noncrystallographic symmetry")
one=crystal(site_text(pos+[5,6,8],1,range(5)),"P -1")
r=run(one,"nonsym")
assert r["metrics"]["independent_molecules"]==1 and r["data"]["residues"][0]["equivalent_components"]==2
salt=(Path(__file__).resolve().parents[1]/"examples/NaCl.cif").read_text()
r=run(salt,"coordination")
p=r["data"]["polyhedra"][0]
assert abs(p["effective_coordination"]-6)<1e-7
assert abs(p["hull"]["volume_A3"]-4*2.82**3/3)<1e-7
assert p["nearest_template"]=="octahedral"
print("Molecular symmetry, enantiomers, permutations, centring, periodic fragments and NaCl octahedron passed")

