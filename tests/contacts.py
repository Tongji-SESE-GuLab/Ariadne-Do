"""Check short-contact decisions against a direct image sum for skew cells."""

import itertools
import json
import math
from pathlib import Path
import random
import subprocess
import sys

rng = random.Random(1729)
cells = []
expected = []
for i in range(200):
    a, b, c = [rng.uniform(5, 15) for _ in range(3)]
    angle = rng.uniform(22, 158)
    g = math.radians(angle)
    p = [rng.random() for _ in range(3)]
    q = [(x + rng.uniform(-0.135, 0.135)) % 1 for x in p]

    def norm(shift):
        x, y, z = [(v - u + s) * k for u, v, s, k in zip(p, q, shift, (a, b, c))]
        return math.hypot(x + y * math.cos(g), y * math.sin(g), z)

    d = min(map(norm, itertools.product(range(-2, 3), repeat=3)))
    expected.append(d < 0.72 * (0.73 + 0.73))  # Gemmi 0.7.5 carbon radius, elem.hpp
    cells.append(f"""data_geom{i}
_cell_length_a {a}
_cell_length_b {b}
_cell_length_c {c}
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma {angle}
_space_group_name_H-M_alt 'P 1'
loop_
_atom_site_label
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
C1 {p[0]} {p[1]} {p[2]}
C2 {q[0]} {q[1]} {q[2]}
""")
out = subprocess.run(
    [str(Path(sys.argv[1]).resolve()), "--json", "--fail-on", "none", "-"],
    input="".join(cells),
    capture_output=True,
    text=True,
    check=True,
)
rows = json.loads(out.stdout)["reports"]
actual = [any(f["id"] == "GEO.SHORT" for f in r["findings"]) for r in rows]
print(len(actual), "cells,", sum(actual), "flagged,", sum(expected), "expected")
assert actual == expected
