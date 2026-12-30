"""CLI regression tests with synthetic data. Uses only the Python standard library."""

from pathlib import Path
import json
import subprocess
import sys
import tempfile
import unittest

EXE = str(Path(sys.argv.pop(1)).resolve())
ROOT = Path(__file__).resolve().parents[1]
SALT = ROOT / "examples/NaCl.cif"
BAD = ROOT / "examples/broken.cif"
FCF = ROOT / "examples/synthetic.fcf"
BASE = """data_model
_cell_length_a 10.0(2)
_cell_length_b 10
_cell_length_c 10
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
C1 C .99 .5 .5 1
"""


def run(*args, text=BASE, code=0):
    p = subprocess.run(
        (
            [EXE, "--json", *map(str, args), "-"]
            if text is not None
            else [EXE, "--json", *map(str, args)]
        ),
        input=text,
        capture_output=True,
        text=True,
        timeout=20,
    )
    assert p.returncode == code, (p.returncode, p.stdout[:1200], p.stderr)
    return json.loads(p.stdout)["reports"]


def ids(r):
    return {f["id"] for f in r["findings"]}


class Tests(unittest.TestCase):
    def test_salt(self):
        r = run(SALT, text=None)[0]
        self.assertFalse(ids(r))
        self.assertEqual(r["metrics"]["sites_cell"], 8)
        self.assertEqual(r["metrics"]["model_electrons"], 112)
        self.assertAlmostEqual(r["metrics"]["model_density_g_cm3"], 2.164, places=3)

    def test_examples(self):
        good, bad = run(SALT, BAD, text=None, code=1)
        self.assertFalse(ids(good))
        self.assertEqual(ids(bad), {"GEO.SHORT", "ADP.NPD", "CELL.VOLUME", "CHEM.SUM"})
        self.assertIn("0.3000", str(bad))

    def test_parser(self):
        for t in (BASE + "C2 C 0 0", BASE + "_cell_length_b 4"):
            self.assertTrue(run(text=t, code=2)[0]["error"])

    def test_invalid_cell(self):
        self.assertIn(
            "CELL.METRIC",
            ids(
                run(
                    text=BASE.replace("alpha 90", "alpha 10").replace(
                        "gamma 90", "gamma 170"
                    ),
                    code=1,
                )[0]
            ),
        )

    def test_coordinate_outside_unit_cell(self):
        self.assertFalse(ids(run(text=BASE.replace(".99", "-2.1"))[0]))

    def test_bad_label_and_occ(self):
        self.assertIn(
            "OCC.RANGE", ids(run(text=BASE + "Zn1 Zn .4 .5 .5 1.1", code=1)[0])
        )
        self.assertIn("SITE.LABEL", ids(run(text=BASE + "c1 C .3 .3 0 1", code=1)[0]))

    def test_mixed_site(self):
        mixed = BASE.replace(".5 1\n", ".5 .4\n") + "O1 O .99 .5 .5 .6"
        self.assertEqual(ids(run(text=mixed)[0]), {"OCC.SHARED"})
        self.assertIn(
            "OCC.OVERLAP", ids(run(text=mixed.replace(".6", ".7"), code=1)[0])
        )

    def test_disorder(self):
        split = (
            BASE.replace("C1 C", "_atom_site_disorder_group\nC1 C").rstrip()[:-1]
            + ".5 1\nC2 C 0 .5 .5 .5 2"
        )
        self.assertFalse(ids(run(text=split)[0]))

    def test_skew_lattice(self):
        # At gamma=5 degrees a-b is short even though both axes are 10 A.
        self.assertIn(
            "GEO.SHORT", ids(run(text=BASE.replace("gamma 90", "gamma 5"), code=1)[0])
        )

    def test_symmetry(self):
        s = BASE.replace("P 1", "P -1")
        self.assertIn("GEO.SHORT", ids(run(text=s, code=1)[0]))
        self.assertIn(
            "SYM.CONFLICT", ids(run(text=BASE + "_space_group_IT_number 2", code=1)[0])
        )
        self.assertIn(
            "SYM.CLOSURE",
            ids(
                run(
                    text=BASE
                    + "loop_\n_space_group_symop_operation_xyz\nx,y,z\nx+1/3,y,z",
                    code=1,
                )[0]
            ),
        )

    def test_missing_symmetry(self):
        r = run(text=BASE.replace("'P 1'", "?"), code=1)[0]
        self.assertIn("SYM.MISSING", ids(r))
        self.assertNotIn("sites_cell", r["metrics"])

    def test_symmetry_metric(self):
        self.assertIn(
            "SYM.METRIC",
            ids(
                run(
                    text=BASE.replace("P 1", "P 4").replace(
                        "length_b 10", "length_b 11"
                    ),
                    code=1,
                )[0]
            ),
        )

    def test_invalid_symbol(self):
        self.assertIn(
            "SITE.ELEMENT", ids(run(text=BASE.replace("C1 C", "Q1 Qq"), code=1)[0])
        )

    def test_model_vs_experiment(self):
        self.assertFalse(ids(run()[0]))
        self.assertIn("EXP.MISSING", ids(run("--mode", "experiment", code=1)[0]))

    def test_threshold(self):
        low = BASE + "_diffrn_measured_fraction_theta_max 0.73"
        self.assertIn("EXP.COMPLETENESS", ids(run(text=low)[0]))
        run("--fail-on", "C", text=low, code=1)
        run("--fail-on", "none", BAD, text=None)

    def test_multiple_blocks(self):
        self.assertEqual(
            len(
                run(
                    text="data_pub\n_foo bar\n"
                    + BASE
                    + BASE.replace("data_model", "data_2")
                )
            ),
            2,
        )

    def test_experiment(self):
        r = run(
            text=BASE
            + "_diffrn_radiation_wavelength 1\n_diffrn_reflns_theta_max 30\n_refine_diff_density_max -2\n_refine_diff_density_min 3",
            code=1,
        )[0]
        self.assertIn("EXP.RESIDUAL", ids(r))
        self.assertAlmostEqual(r["metrics"]["d_min_A"], 1)

    def test_adp(self):
        s = (
            BAD.read_text()
            .replace("0.03 0 0", "0.00 0 0")
            .replace(
                "_atom_site_occupancy",
                "_atom_site_occupancy\n_atom_site_U_iso_or_equiv",
            )
            .replace("0.5 1\n", "0.5 1 .02\n")
        )
        self.assertFalse(any(i.startswith("ADP.") for i in ids(run(text=s, code=1)[0])))
        self.assertIn("ADP.UEQ", ids(run(text=s.replace("1 .02", "1 .04"), code=1)[0]))

    def test_fcf(self):
        r = run("--fcf", FCF, SALT, text=None, code=1)[0]
        self.assertEqual(ids(r), {"FCF.ABSENCE"})
        self.assertAlmostEqual(r["metrics"]["fcf_R1_all"], 6 / 19)
        self.assertAlmostEqual(r["metrics"]["fcf_R1_2sigma"], 5 / 19)

    def test_fcf_amplitude_and_pairing(self):
        with tempfile.TemporaryDirectory() as tmp:
            f = Path(tmp) / "trial.fcf"
            s = (
                FCF.read_text()
                .replace("F_squared_calc", "F_calc")
                .replace("1 81", "1 9")
                .replace("1 25\n", "1 5\n")
            )
            f.write_text(s)
            r = run("--fcf", f, SALT, text=None, code=1)[0]
            self.assertAlmostEqual(r["metrics"]["fcf_R1_all"], 6 / 19)
            f.write_text(s + "\n_cell_length_a 10")
            self.assertEqual(
                ids(run("--fcf", f, SALT, text=None, code=1)[0]), {"FCF.CELL"}
            )

    def test_batch_continues_after_error(self):
        r = run(ROOT / "absent.cif", SALT, text=None, code=2)
        self.assertTrue(r[0]["error"])
        self.assertFalse(r[1]["error"])


if __name__ == "__main__":
    unittest.main()
