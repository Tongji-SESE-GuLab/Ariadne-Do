"""Small independent validation models for paired files, projected s.u.s and disorder."""
from pathlib import Path
import json
import math
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()
examples = Path(__file__).resolve().parents[1] / "examples"


def compute(body, command="geometry", rules="scientific", *args):
    run = subprocess.run([exe, command, "-", "--mode", "experiment", "--rules", rules,
                          "--deep", "--json", "--fail-on", "none", *args],
                         input=body, text=True, capture_output=True)
    assert run.returncode == 0, (run.stderr[:240], run.stdout[:440])
    r = json.loads(run.stdout)["reports"][0]
    return r, {f["code"] for f in r["findings"]}


model = """data_test
_cell_length_a 10
_cell_length_b 11
_cell_length_c 12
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
"""
observed = model + """C1 C .1000(2) .2000(1) .30 1
C2 C .2500(3) .2000(1) .30 1
C3 C .4000(40) .2000(1) .30 .4
loop_
_geom_bond_atom_site_label_1
_geom_bond_atom_site_label_2
_geom_bond_distance
C1 C2 1.500(4)
C2 C3 1.500(40)
"""
raw, codes = compute(observed)
assert math.isclose(raw["metrics"]["bond_precision_CC_A"], .022) and "PLAT340" in codes
compat, codes = compute(observed, "geometry", "current")
v = compat["data"]["bond_precision"]
assert v["ordered_count"] == 1 and v["partially_occupied_count"] == 1
assert math.isclose(v["ordered_propagated_mean_su_A"], math.hypot(.002, .003))
assert math.isclose(v["mean_su_A"], .004) and "PLAT340" not in codes
assert math.isclose(v["reported_mean_su_A"], .022)

# Missing U11 for an atom along a. In contrast, U12 and U13 have zero weight here.
pair = model + """C1 C .1 .2 .3 1
C2 C .25 .2 .3 1
loop_
_atom_site_aniso_label
_atom_site_aniso_U_11
_atom_site_aniso_U_22
_atom_site_aniso_U_33
_atom_site_aniso_U_12
_atom_site_aniso_U_13
_atom_site_aniso_U_23
C1 0.020(1) 0.02 0.02 0 0 0
C2 0.080 0.02 0.02 0 0 0
"""
r, codes = compute(pair)
assert "PLAT230" not in codes and r["metrics"]["rigid_bonds_without_su"] == 1
q = r["data"]["rigid_bonds"][0]
assert q["z"] is None and q["projection"] is None and not q["screened"]
assert math.isclose(q["delta_A2"], .06)
r, codes = compute(pair.replace("0.080 ", "0.080(2) "))
assert "PLAT230" in codes
assert math.isclose(r["data"]["rigid_bonds"][0]["z"], .06 / math.hypot(.001, .002))

# A negative PART can cross a cell boundary as one molecule. Its close
# inversion image does not form a covalent bond to the same disordered part.
split = model.replace("'P 1'", "'P -1'") + """_atom_site_disorder_assembly
_atom_site_disorder_group
O1 O 1.01 .53 0 .5 A -1
H1 H .92 .53 0 .5 A -1
"""
r, codes = compute(split)
assert [(v["a"], v["b"]["atom"]) for v in r["data"]["bonds"]] == [("O1", "H1")]
assert "PLAT420" in codes and "GEO.SHORT" not in codes
r, _ = compute(split.replace("A -1", "A 1"))
assert len(r["data"]["bonds"]) > 1

# Check a chiral tetrahedral molecule. An achiral molecule in P1 alone
# cannot establish a missing absolute configuration declaration.
chiral = model + "C1 C .5 .5 .5 1\n"
for i, (atom, length, signs) in enumerate([
        ("I", 2.12, [1, 1, 1]), ("Br", 1.93, [1, -1, -1]),
        ("Cl", 1.78, [-1, 1, -1]), ("F", 1.38, [-1, -1, 1])]):
    coords = [0.5 + sign*length/cell/math.sqrt(3) for cell, sign in zip([10, 11, 12], signs)]
    chiral += f"{atom}{i} {atom} " + " ".join(map(str, coords)) + " 1\n"
assert "PLAT035" in compute(chiral, "geometry", "current")[1]
assert "PLAT035" not in compute(chiral + "_chemical_absolute_configuration unk\n")[1]
assert "PLAT035" not in compute(pair)[1]

salt = (examples / "NaCl.cif").read_text()
fcf = examples / "synthetic.fcf"
assert {"PLAT010", "PLAT995"} <= compute(salt, "check", "current")[1]
assert "PLAT010" not in compute(salt, "check", "current", "--fcf", fcf)[1]
other = salt.replace("data_rocksalt", "data_other")
for mode in ["scientific", "current"]:
    r, codes = compute(other, "check", mode, "--fcf", fcf)
    assert r["metrics"]["fcf_rows"] == 4
    assert r["info"]["reflection_label_match"] == "no"
    assert r["info"]["reflection_pair"] == "accepted"
    assert ("PLAT010" in codes) == (mode == "current")
print("Ordered-bond and table precision, missing and directional Uij s.u., negative PART, configuration and FCF pairing passed")


# Legacy instructions can be stored as an IUCr multiline value. One
# continuation and one comment are part of the first instruction.
old = model + """C1 C .1 .2 .3 1
C2 C .25 .2 .3 1
_iucr_refine_instructions_details
;
TITL experiment
DFIX 1.5 =
  C1 C2 ! DFIX
REM DFIX 1.4 C1 C2
isor 0.01 C1
DFIX_1 1.50 C1 C2
HKLF 4
END
DFIX 1.3 C1 C2
;
"""
legacy, flags = compute(old,"geometry","current")
assert {"PLAT172","PLAT186"} <= flags
ev = next(f for f in legacy["findings"] if f["code"]=="PLAT172")
assert ev["evidence"]["count"]==2
assert [old.splitlines()[k-1].split()[0] for k in ev["evidence"]["cif_lines"]]==["DFIX","DFIX_1"]
assert ev["evidence"]["field"]=="_iucr_refine_instructions_details"
fab=old+"""_shelx_fab_file
;
1 1 1 2.3 -1.2
0 0 0 0 0
loop_
  _platon_squeeze_void_nr
  _platon_squeeze_void_volume
1  98.2
;
"""
squeezed, flags=compute(fab,"geometry","current")
ev=next(f for f in squeezed["findings"] if f["code"]=="PLAT869")
assert fab.splitlines()[ev["evidence"]["cif_line"]-1].strip()=="_platon_squeeze_void_nr"
assert ev["evidence"]["embedded_fab"]
assert "PLAT869" not in compute(fab.split("0 0 0 0 0")[0]+"0 0 0 0 0\n;\n","geometry","current")[1]

# Generate trigonal C bonded to a methyl group across the a boundary.
# Nearest trans angle is exactly 180 - offset.
def methyl(offset):
    s=model+"C1 C .95 .5 .5 1\nC2 C .10 .5 .5 1\n"
    for j in range(2):
        s+=f"C{j+3} C .17 {.5+(1-2*j)*1.21/11} .5 1\n"
    for j in range(3):
        phi=math.radians(120*j+offset)
        d=.96*math.sqrt(8)/3
        s+=f"H{j+1} H .918 {.5+d*math.cos(phi)/11} {.5+d*math.sin(phi)/12} 1\n"
    return s
trig, flags=compute(methyl(.4),"geometry","current")
e=next(f["evidence"]for f in trig["findings"]if f["code"]=="PLAT380")
assert math.isclose(abs(e["torsion_deg"]),179.6)
assert e["sites"][2]["translation"]==[1,0,0]
assert "PLAT380" not in compute(methyl(.6),"geometry","current")[1]
assert len(trig["data"]["methyl_geometry"][0]["angles"])==6
print("Legacy multiline restraints, SQUEEZE versus generic FAB, translated methyl geometry passed")
