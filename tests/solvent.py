"""Known-volume and known-electron periodic solvent tests."""
from pathlib import Path
import sys
import subprocess
import tempfile
import itertools
import math
import json
import gemmi
import numpy as np

exe = Path(sys.argv[1]).resolve()

def run(*argv):
    p = subprocess.run([exe, *argv, "--json"], text=True, capture_output=True, timeout=120)
    assert p.returncode == 0, (p.stdout[:600], p.stderr)
    return json.loads(p.stdout)["reports"][0]

def cubic(a):
    return f"""data_model
_cell_length_a {a}
_cell_length_b {a}
_cell_length_c {a}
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
_atom_site_U_iso_or_equiv
"""

with tempfile.TemporaryDirectory() as td:
    d = Path(td)
    model = d / "framework.cif"
    model.write_text(cubic(10) + "C1 C 0.19 0.41 0.67 .02\n")
    v = run("void", model, "--grid", "0.1", "--probe", "0")
    exact = 4 * math.pi * 1.70 ** 3 / 3
    assert abs(v["metrics"]["vdw_volume_A3"] / exact - 1) < 0.02
    assert v["metrics"]["channel_dimension"] == 3
    assert abs(1000 - v["metrics"]["accessible_volume_A3"] - v["metrics"]["vdw_volume_A3"]) < 1e-9
    a = 12
    host = cubic(a)
    for i, h in enumerate(itertools.product(range(3), repeat=3)):
        if h != (0, 0, 0):
            host += f"Br{i} Br " + " ".join(str(x / 3) for x in h) + " 0.02\n"
    model.write_text(host)
    fcf = d / "observed.fcf"
    fields = ["index_h", "index_k", "index_l", "F_squared_meas", "F_squared_sigma", "F_squared_calc"]
    it = gemmi.Element("Br").it92
    F000, U = 8.0, 0.12
    with fcf.open("w") as f:
        f.write("data_model\nloop_\n" + "".join("_refln_" + name + "\n" for name in fields))
        for h in itertools.product(range(-16, 17), repeat=3):
            q2 = sum(x*x for x in h) / a**2
            if h >= (0,0,0) or q2 > 1.0/0.75**2:
                continue
            scale = -2 * math.pi**2 * q2
            fc = (26 if all(x % 3 == 0 for x in h) else -1) * it.calculate_sf(q2/4) * math.exp(scale * 0.02)
            fo = fc + F000 * math.exp(scale * U)
            f.write(" ".join(map(str, [*h, fo**2, 0.1, fc**2])) + "\n")
    r = run("squeeze", model, "--fcf", fcf, "--mode", "experiment", "--grid", "0.25",
            "--cycles", "24", "--fab", d/"correction.fab", "--map", d/"density.map")
    z = r["metrics"]
    m = gemmi.read_ccp4_map(str(d/"density.map"))
    integrated = np.array(m.grid, copy=False).mean() * m.grid.unit_cell.volume
    assert abs(integrated - z["solvent_electrons"]) < 2e-4
    print("Projected electrons", z["solvent_electrons"], "expected", F000, "R1", z["solvent_R1_before"], z["solvent_R1_after"])
    assert abs(z["solvent_electrons"] - F000) < 0.20
    assert z["solvent_R1_after"] < z["solvent_R1_before"] * 0.05
    assert z["channel_dimension"] == 0
    f = (d/"correction.fab").read_text().splitlines()
    assert any(l.startswith("    0    0    0") for l in f)
    assert all(len(l) == 35 for l in f[:200])


    # Verify the full projection -> FAB -> coherent refinement round trip.
    # The synthetic observations contain real IT92 amplitudes, no resonant term.
    # Reimport at the same frozen host geometry and fit the intensity scale.
    loop = "_atom_site_U_iso_or_equiv"
    fields = ["f_prime","f_double_prime","refine_xyz","refine_u"]
    ref = host.replace(loop,loop+''.join('\n_ariadne_atom_site_'+f for f in fields))
    model.write_text(ref.replace(" 0.02\n"," 0.02 0 0 0 0\n").replace("data_model","data_model\n_diffrn_radiation_wavelength .71073"))
    evidence = run("refine", model, "--fcf", fcf, "--solvent-factors", d/"correction.fab",
                   "--solvent-fit", "fixed", "--out-dir", d/"fit", "--adp", "input", "--fail-on", "none")
    card = evidence["data"]["decision"]
    assert card["solvent_factors"]["missing_work"] == 0 and card["converged"],card
    assert card["R1_work"] < z["solvent_R1_before"] * .05
    print("Fixed FAB reimport",card["R1_work"])
