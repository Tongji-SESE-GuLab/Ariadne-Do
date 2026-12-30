"""Numerical and end-to-end tests for the native deep engine."""

from pathlib import Path
import sys, subprocess, json, struct, tempfile, unittest, math

exe = Path(sys.argv.pop(1)).resolve()
root = Path(__file__).resolve().parents[1]
salt = root / "examples/NaCl.cif"
fcf = root / "examples/synthetic.fcf"
base = """data_s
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
_atom_site_U_iso_or_equiv
"""
loop = """loop_
_refln_index_h
_refln_index_k
_refln_index_l
_refln_F_squared_meas
_refln_F_squared_sigma
_refln_F_squared_calc
"""


def run(*args, body=None, fail=False):
    p = subprocess.run(
        [str(exe), "--json", "--deep", "--fail-on", "none", *map(str, args)]
        + (["-"] if body else []),
        input=body,
        text=True,
        capture_output=True,
        timeout=30,
    )
    assert p.returncode == (2 if fail else 0), p.stdout[:600] + p.stderr
    return json.loads(p.stdout)["reports"][0]


def ids(r):
    return set(i["id"] for i in r["findings"])


class Physics(unittest.TestCase):
    def test_extra_sym(self):
        r = run(body=base + "C1 C .1 .2 .3 .02\nC2 C .6 .2 .3 .02\n")
        self.assertIn("PLAT110", ids(r))
        self.assertIn("PLAT111", ids(r))

    def test_network(self):
        r = run(body=base.replace("a 10", "a 1.5") + "C1 C .1 .2 .3 .02\n")
        self.assertEqual(r["metrics"]["network_dimension"], 1)

    def test_contact_table(self):
        r = run(
            body=base
            + "C1 C .1 .2 .3 .02\nC2 C .25 .2 .3 .02\nloop_\n_geom_bond_atom_site_label_1\n_geom_bond_atom_site_label_2\n_geom_bond_distance\nC1 C2 1.400(1)\n"
        )
        self.assertIn("PLAT701", ids(r))

    def test_rigid_bond(self):
        r = run(body=base + """C1 C .1 .2 .3 .02
C2 C .25 .2 .3 .04
loop_
_atom_site_aniso_label
_atom_site_aniso_U_11
_atom_site_aniso_U_22
_atom_site_aniso_U_33
_atom_site_aniso_U_12
_atom_site_aniso_U_13
_atom_site_aniso_U_23
C1 0.020(1) 0.02 0.02 0 0 0
C2 0.080(1) 0.02 0.02 0 0 0
""")
        self.assertIn("PLAT230", ids(r))

    def test_fcf_map(self):
        with tempfile.TemporaryDirectory() as d:
            out = Path(d) / "diff.map"
            r = run("--map", out, "--fcf", fcf, salt)
            m = r["metrics"]
            self.assertLess(m["map_max_imag"], 1e-9)
            data = out.read_bytes()
            self.assertEqual(data[208:212], b"MAP ")
            size = math.prod(struct.unpack("<iii", data[:12]))
            v = struct.unpack("<%df" % size, data[1024:])
            self.assertAlmostEqual(max(v), m["map_max"])
            self.assertAlmostEqual(min(v), m["map_min"])
            self.assertLess(abs(sum(v) / size), 1e-6)
            run("--map", out, "--fcf", fcf, salt, fail=True)
            self.assertEqual(data, out.read_bytes())

    def test_hkl(self):
        r = run(
            body=base
            + "C1 C .1 .2 .3 .02\n_shelx_hkl_file\n;\n   1   0   0   30.00    1.00\n   0   0   0    0.00    0.00\n;\n"
        )
        self.assertEqual(r["metrics"]["Fc_rows"], 1)

    def test_single_atom_analytic(self):
        # Neutral C at x=1/4. International Tables 1992. Fo=Fc*1.7.
        rows = []
        for h in range(1, 6):
            st2 = (h / 20) ** 2
            f = (
                0.2156
                + sum(
                    a * math.exp(-b * st2)
                    for a, b in zip(
                        [2.31, 1.02, 1.5886, 0.865], [20.8439, 10.2075, 0.5687, 51.6512]
                    )
                )
            ) * math.exp(-8 * math.pi**2 * 0.02 * st2)
            rows.append(f"{h} 0 0 {(1.7*f)**2} 1 {f*f}")
        r = run(body=base + "C1 C .25 .2 .3 .02\n" + loop + "\n".join(rows) + "\n")
        self.assertAlmostEqual(r["metrics"]["Fc_scale_to_Fo"], 1.7, places=6)
        self.assertLess(r["metrics"]["Fc_R1_all"], 1.0e-6)
        self.assertLess(r["metrics"]["map_rms"], 1.0e-8)

    def test_twin_candidates(self):
        r = run(body=base + "C1 C .1 .2 .3 .02\nO1 O .23 .12 .5 .03\n")
        self.assertGreater(r["metrics"]["metric_twin_candidates"], 0)

    def test_BVS(self):
        r = run(
            body=base + "Zn1 Zn .5 .5 .5 .02\nO1 O .7 .5 .5 .02\nO2 O .3 .5 .5 .02\n"
        )
        self.assertAlmostEqual(
            r["metrics"]["BVS_II_Zn1"], 2 * math.exp((1.704 - 2) / 0.37)
        )

    def test_missing_fcf(self):
        r = run("--map", "unused.map", body=base + "C1 C .1 .2 .3 .02\n", fail=True)
        self.assertIn("MAP.ERROR", ids(r))


if __name__ == "__main__":
    unittest.main()
