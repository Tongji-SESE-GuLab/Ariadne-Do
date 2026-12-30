"""Unwrapped operation composition, archived CIF checks, and independent reflection counts."""
import argparse
import json
import math
import subprocess
from pathlib import Path

import gemmi as gemmi

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("exe", type=Path)
parser.add_argument("--inputs", type=Path)
a = parser.parse_args()


def run(text, rules="current", date=None):
    extra = ["--as-of", date] if date else []
    args = [a.exe.resolve(), "geometry", "-", "--mode", "experiment", "--rules", rules,
            "--json", "--fail-on", "none", *extra]
    result = subprocess.run(args, input=text, text=True, capture_output=True)
    assert result.returncode == 0, (result.stderr, result.stdout[:530])
    return json.loads(result.stdout)["reports"][0]


def findings(report, code):
    return [v for v in report["findings"] if v["code"] == code]


def check_paths(report):
    alert, = findings(report, "PLAT804")
    evidence = alert["evidence"]
    assert evidence["range"] == [-5, 4]
    assert len(evidence["examples"]) == evidence["count"]
    seen = set()
    kinds = set()

    def apply(image, xyz):
        f = gemmi.Op(image["symop"]).apply_to_xyz(xyz)
        return [p + t for p, t in zip(f, image["translation"])]

    for item in evidence["examples"]:
        im = item["result"]
        key = (im["symop"], tuple(im["translation"]))
        assert key not in seen and im["code"] is None
        seen.add(key)
        assert any(x < -5 or x > 4 for x in im["translation"])
        for pair in item["paths"]:
            kinds.add(pair["source"])
            for v in [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]:
                direct = apply(im, v)
                steps = apply(pair["left"], apply(pair["right"], v))
                assert math.dist(direct, steps) < 1e-11
    return len(seen), kinds


header = """data_probe
_cell_length_a 8
_cell_length_b 10
_cell_length_c 12
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_space_group_name_H-M_alt 'P 21 21 21'
_diffrn_reflns_theta_max 30
_diffrn_radiation_wavelength 1
_refine_ls_abs_structure_Flack 0.49(4)
_exptl_crystal_size_max 0.4
_exptl_crystal_size_mid 0.3
_exptl_crystal_size_min 0.2
_exptl_absorpt_correction_type multi-scan
_exptl_absorpt_coefficient_mu 2.00
_exptl_absorpt_correction_T_min 0.50
_exptl_absorpt_correction_T_max 0.90
"""
sites = """loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
C1 C .1 .2 .3
"""
cell = gemmi.UnitCell(8, 10, 12, 90, 90, 90)
count = gemmi.count_reflections(cell, gemmi.SpaceGroup("P 21 21 21"), 1.0)
probe = header + f"_reflns_number_total {count + 52}\n" + sites
r = run(probe, "archive", "2009-05")
est = r["data"]["archive_Friedel_estimate"]
assert est["unique_count_Friedel_merged"] == count and est["estimated_Friedel_pairs"] == 52, (count, est)
assert findings(r, "REFLT03")[0]["signature"] == "REFLT03_ALERT_4_G"
assert abs(findings(r, "STRVA01")[0]["evidence"]["distance_from_half_su"] - .25) < 1e-12
ts = findings(r, "ABSTM02")[0]["evidence"]
assert ts["reported"] == [.5, .9] and abs(ts["scaled"][1] - math.exp(-.4)) < 1e-12
assert abs(ts["scaled"][0] / ts["scaled"][1] - .5 / .9) < 1e-12
later = run(probe.replace("0.49(4)", "0.05(3)"), "archive", "2016-04")
assert not any(findings(later, code) for code in ["ABSTM02", "REFLT03", "STRVA01"])
centric = run(probe.replace("P 21 21 21", "P -1"), "archive", "2009-05")
assert not any(findings(centric, code) for code in ["REFLT03", "STRVA01"])
print("Friedel counts against Gemmi, absolute structure, era and absorption ratio passed")

if a.inputs:
    def example(ident):
        return (a.inputs / f"PMC{ident}.cif").read_text(errors="replace")

    def oxygen_contact(rows):
        for row in rows:
            if row["code"] != "PLAT430":
                continue
            e = row["evidence"]
            if {e[s]["atom"] for s in ("a", "b")} == {"O6", "O1W"}:
                return e["distance_A"]
        raise AssertionError("O6..O1W absent")

    initial = example(4257313)
    corr = run(initial)
    assert check_paths(corr)[0] == 2
    assert not findings(corr, "PLAT430")
    d = oxygen_contact(corr["data"]["packing_contact_candidates"])
    assert abs(d - 2.81) < .001
    assert abs(oxygen_contact(run(initial, "scientific")["findings"]) - d) < 1e-8
    raw = gemmi.cif.read_string(initial)
    b = next(b for b in raw if b.find_loop("_atom_site_label"))
    for row in b.find("_atom_site_fract_", ["x", "y", "z"]):
        for j in range(3):
            row[j] = f"{gemmi.cif.as_number(row[j])-1:.8f}"
    for rules in ["scientific", "current"]:
        moved = run(raw.as_string(), rules)
        assert not findings(moved, "PLAT804")
        assert abs(oxygen_contact(moved["findings"]) - d) < 1e-8
    assert check_paths(run(example(4051099))) == (1, {"hydrogen-bond path"})
    n = 0
    for ident in [2960511, 3089120, 3343847, 3414131, 3588465]:
        text = example(ident)
        b = next(b for b in gemmi.cif.read_string(text) if b.find_loop("_atom_site_label"))
        structure = gemmi.make_small_structure_from_block(b)
        theta = gemmi.cif.as_number(b.find_value("_diffrn_reflns_theta_max"))
        wl = gemmi.cif.as_number(b.find_value("_diffrn_radiation_wavelength"))
        expected = gemmi.count_reflections(structure.cell, structure.spacegroup, .5 * wl / math.sin(math.radians(theta)))
        count = run(text, "archive", "2012-12")["data"]["archive_Friedel_estimate"]["unique_count_Friedel_merged"]
        assert expected == count, (ident, expected, count)
        n += 1
    print("Packing operations, distinct products, ASU translation and", n, "public Friedel counts passed")

