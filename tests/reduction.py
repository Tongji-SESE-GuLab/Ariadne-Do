"""Independent metric and basis checks with Gemmi and NumPy."""
import json
from pathlib import Path
import subprocess
import sys
import numpy as np
import gemmi as g

exe = Path(sys.argv[1]).resolve()
rng = np.random.default_rng(8216)
cases = []
while len(cases) < 180:
    p = [*rng.uniform(3, 33, 3), *rng.uniform(43, 133, 3)]
    c = g.UnitCell(*p)
    if c.volume > 0.35 * np.prod(p[:3]):
        cases.append((p, "P 1"))
cases.extend([
    ([9, 9, 9, 90, 90, 90], "F m -3 m"),
    ([9, 9, 9, 90, 90, 90], "I m -3 m"),
    ([9, 9, 27, 90, 90, 120], "R -3 m:H"),
    ([8, 12, 17, 90, 100.5, 90], "C 1 2/c 1"),
    ([8, 12, 17, 90, 90, 90], "A m m 2"),
    ([8, 12, 17, 90, 90, 90], "B 2 1 1"),
])
for p, sg in cases:
    r = json.loads(subprocess.check_output([exe, "reduce", "--json", "--cell",
                                            ",".join(str(v) for v in p), "--sg", sg]))
    v = r["reports"][0]["data"]["reduction"]
    cell = g.UnitCell(*p)
    gv = g.GruberVector(cell, v["centering"], True)
    gv.niggli_reduce()
    assert np.allclose(gv.parameters, v["G6_A2"], atol=1e-6), (p, gv.parameters, v)
    P, H, X = [np.array(v[f]) for f in ("direct_basis_right_matrix",
                                        "hkl_left_matrix", "fractional_left_matrix")]
    A = np.array(cell.orth.mat)
    assert np.allclose(np.linalg.inv(P), X)
    assert np.allclose(np.linalg.inv(A @ P).T @ H, np.linalg.inv(A).T)
    assert np.allclose(X.T @ H, np.eye(3))
print(f"{len(cases)} independent Niggli G6 and dual basis comparisons passed")

