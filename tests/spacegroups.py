"""Optional integration test. Requires Python Gemmi 0.7.5 for fixture generation."""

import json
from pathlib import Path
import subprocess
import sys
import gemmi

exe = str(Path(sys.argv[1]).resolve())
groups = list(gemmi.spacegroup_table())
parts = []
for i, sg in enumerate(groups):
    gamma = (
        120
        if sg.crystal_system_str() in ("hexagonal", "trigonal") and sg.ext != "R"
        else 90
    )
    ops = "\n".join(op.triplet() for op in sg.operations())
    parts.append(f"""data_test_{i}
_cell_length_a 60
_cell_length_b 60
_cell_length_c 60
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma {gamma}
_space_group_IT_number {sg.number}
_space_group_name_H-M_alt '{sg.xhm()}'
loop_
_space_group_symop_operation_xyz
{ops}
loop_
_atom_site_label
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
C1 0.12345 0.24789 0.36215
""")
out = subprocess.run(
    [exe, "--json", "--fail-on", "none", "-"],
    input="".join(parts),
    text=True,
    capture_output=True,
    check=True,
)
rows = json.loads(out.stdout)["reports"]
assert len(rows) == len(groups)
bad = []
for sg, r in zip(groups, rows):
    problems = [f for f in r["findings"] if f["id"].startswith("SYM.")]
    if problems or r["metrics"].get("sites_cell") != len(sg.operations()):
        bad.append((sg.xhm(), problems))
print(
    len(rows),
    "settings,",
    len(set(sg.number for sg in groups)),
    "space groups,",
    len(bad),
    "failed",
)
if bad:
    print(bad[:10])
    sys.exit(1)
