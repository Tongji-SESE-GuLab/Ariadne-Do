"""Cross-check direct and reciprocal changes with Gemmi, including genuine F(hkl)."""
from pathlib import Path
import json
import subprocess
import sys
import tempfile
import gemmi
import numpy as np

exe = Path(sys.argv[1]).resolve()
rng = np.random.default_rng(821976)
base = Path(__file__).resolve().parents[1] / "examples"


def run(*args, ok=True):
    p = subprocess.run([exe, *args, "--json"], capture_output=True, text=True)
    assert (p.returncode == 0) == ok, (args, p.returncode, p.stderr, p.stdout[:800])
    r = json.loads(p.stdout)["reports"][0]
    assert r["error"] != ok, (args, r)
    return r


def simple(cell, spacegroup="P 1"):
    tags = ["length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma"]
    return ("data_mix\n" + "".join(f"_cell_{k} {x:.5f}(2)\n" for k, x in zip(tags, cell)) +
            f"_space_group_name_H-M_alt '{spacegroup}'\n" + """_cell_formula_units_Z 1
_diffrn_radiation_wavelength 0.71073
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
_atom_site_U_iso_or_equiv
N1 N .123456(5) .32486(3) .578900(7) 1 .039
Zn1 Zn .101302(8) .29082(5) .385600(7) .56(3) .023
loop_
_atom_site_aniso_label
_atom_site_aniso_U_11
_atom_site_aniso_U_22
_atom_site_aniso_U_33
_atom_site_aniso_U_12
_atom_site_aniso_U_13
_atom_site_aniso_U_23
N1 .05123(7) .04152(9) .03050(6) -.01210(4) .00261(8) -.00225(8)
Zn1 .02422(5) .03510(7) .01955(7) .00322(3) .00102(3) .00497(2)
""")


def factor(st, hs):
    # Use each symmetry operation in reciprocal space. Gemmi handles the
    # scattering factors, cell metric and CIF ADP interpretation.
    ops = [gemmi.Op(s) for s in st.symops] or st.spacegroup.operations()
    inv = np.array(st.cell.reciprocal().parameters[:3])
    d = np.array([st.cell.calculate_d(h.tolist()) for h in hs])
    f = np.zeros(len(hs), complex)
    for site in st.sites:
        scatter = [site.element.it92.calculate_sf(0.25 / x**2) for x in d]
        for op in ops:
            equiv = hs @ (np.array(op.rot) / op.DEN)
            t = np.array(op.tran) / op.DEN
            phase = equiv @ np.array(list(site.fract)) + hs @ t
            p = equiv * inv
            damp = np.sum((p @ np.array(site.aniso.as_mat33())) * p, axis=1)
            f += site.occ * np.array(scatter) * np.exp(2j * np.pi * phase - 2 * np.pi**2 * damp)
    return d, f


def read_cif(s):
    return gemmi.make_small_structure_from_block(gemmi.cif.read_string(s).sole_block())


def loadhkl(p):
    out = []
    for row in p.read_text().splitlines()[:-1]:
        out.append([int(row[i:i+4]) for i in (0,4,8)] + [float(row[12:20]),float(row[20:28]),int(row[28:].strip() or 0)])
    return np.array(out)


with tempfile.TemporaryDirectory() as d:
    tmp = Path(d)
    salt, fcf = base / "NaCl.cif", base / "synthetic.fcf"
    prim = run("transform", salt, "--reindex", "primitive", "--fcf", fcf,
               "--omit-absent", "--out-dir", tmp / "prim")
    assert prim["data"]["new_cell_contents"] == {"Na":1,"Cl":1}
    assert abs(prim["metrics"]["new_volume_A3"] * 4 - 5.64**3) < 2e-9
    assert prim["metrics"]["removed_absences"] == 1
    assert np.allclose(loadhkl(tmp / "prim/data.hkl")[:,3], [100,25,-1])
    cc = tmp / "salt.cif"
    cc.write_text(salt.read_text().replace("5.640","5.640(2)"))
    s = run("transform",cc,"--supercell","2,2,1")
    assert s["metrics"]["new_cell_sites"] == 32
    assert np.allclose(s["data"]["new_cell_su"][:3],[.004,.004,.002])
    s = run("transform",cc,"--reindex","primitive")
    assert np.allclose(s["data"]["new_cell_su"][:3],.002/np.sqrt(2),rtol=.005)
    assert s["data"]["new_cell_su"][3:] == [None]*3
    run("transform", salt, "--fcf", fcf, "--reindex", "primitive", ok=False)
    run("transform", salt, "--reindex", "1/2,0,0,0,1,0,0,0,1", ok=False)
    run("transform", salt, "--reindex", "2,0,0,0,1,0,0,0,1", ok=False)
    assert run("transform", salt, "--p1")["metrics"]["new_asu_sites"] == 8

    cases = []
    for _ in range(18):
        cell = [*rng.uniform(6, 19, 3), *rng.uniform(63, 114, 3)]
        H = rng.permutation(np.eye(3,dtype=int))
        i,j = rng.choice(3,size=2,replace=False)
        H[i] += rng.choice([-2,-1,1,2])*H[j]
        cases.append((cell,"P 1",H))
    for name,cell in [("P -1",[9,12,15,95,91,86]),("P 21/c",[9,12,15,90,98,90]),
                      ("P 21 21 21",[9,12,15,90,90,90]),("P 41",[9,9,15,90,90,90]),
                      ("R 3:H",[8,8,15,90,90,120]),("F d -3 m:2",[19,19,19,90,90,90])]:
        H = np.array([[0,1,0],[0,0,1],[1,0,0]])
        cases.append((cell,name,H))
    src, back = tmp / "start.cif", tmp / "return.cif"
    for cell,name,H in cases:
        src.write_text(simple(cell,name))
        mat = lambda M: ",".join(map(str,M.flatten()))
        r = run("transform",src,"--shift","1/4,-1/8,1/3","--reindex",mat(H))
        back.write_text(r["data"]["content"])
        a, b = read_cif(src.read_text()),read_cif(back.read_text())
        ks = rng.integers(-8,9,(45,3))
        ks = ks[np.any(ks,axis=1)]
        kt = ks @ H.T
        d1,f1 = factor(a,ks)
        d2,f2 = factor(b,kt)
        assert np.allclose(d1,d2,atol=2e-10,rtol=2e-10), (name,cell,H)
        phase = np.exp(2j*np.pi*(kt @ np.array([.25,-.125,1/3])))
        assert np.allclose(f1*phase,f2,rtol=1e-6,atol=1e-6), (name,np.max(np.abs(f1*phase-f2)))
        inv = np.rint(np.linalg.inv(H)).astype(int)
        rev = run("transform",back,"--reindex",mat(inv))
        sv = read_cif(rev["data"]["content"])
        for s, t in zip(a.sites,sv.sites):
            assert np.allclose(np.array(s.aniso.as_mat33()),np.array(t.aniso.as_mat33()),atol=1e-10,rtol=1e-8)
        assert np.isclose(r["metrics"]["model_density_g_cm3"],rev["metrics"]["model_density_g_cm3"],rtol=1e-10)
    src.write_text(simple([10,11,14,90,97,90],"P 21/c"))
    a = read_cif(src.read_text())
    for args, H in [(("--p1",),np.eye(3,dtype=int)),(("--supercell","2,2,3"),np.diag([2,2,3]))]:
        b = read_cif(run("transform",src,*args)["data"]["content"])
        d,f = factor(a,ks)
        e,g = factor(b,ks @ H.T)
        assert np.allclose(d,e) and np.allclose(f*np.linalg.det(H),g,atol=1e-6,rtol=1e-6)

    meta = tmp/"meta.json"
    meta.write_text(json.dumps(dict(cell=[10,11,12,90,90,90],sg="P 1",hklf=4,
                                    formula="C",Z=1,wavelength=.71073,
                                    basis=[[0,1,0],[1,0,0],[0,0,1]],hkl_scale=2.5)))
    ins = tmp / "model.ins"
    ins.write_text("TITL carbon\nCELL .71073 10 11 12 90 90 90\nZERR 1 .005 .002 .003 0 0 0\nLATT -1\n"
                   "SFAC C\nUNIT 1\nC1 1 .2 .3 .4 11 .03\nHKLF 4 2.5 0 1 0 1 0 0 0 0 1\nEND\n")
    obs = tmp / "data.hkl"
    obs.write_text("1 2 3 120 2\n2 4 1 80 1\n3 -1 -2 22 1\n0 0 0 0 0\n")
    args = ["--reindex","0,1,0,0,0,1,1,0,0"]
    for i,params in enumerate([(obs,"--meta",meta),(ins,"--hkl",obs),(ins,"--meta",meta,"--hkl",obs)]):
        out = tmp/f"c{i}"
        r = run("prepare",*params,*args,"--out-dir",out)
        assert np.allclose(loadhkl(out/"data.hkl")[0], [1,3,2,300,5,0])
        assert np.array_equal(json.loads((out / "experiment.json").read_text())["basis"],np.eye(3))
        if i==1:
            assert "11.00000(200)" in (out/"model.cif").read_text()
    out = tmp/"mix"
    r = run("prepare",obs,"--meta",meta,"--combine",obs,*args,"--out-dir",out)
    assert r["data"]["scales"][0]["I_scale"] == 1
    out = tmp/"obs"
    run("prepare",ins,"--fcf",fcf,"--out-dir",out)
    assert np.array_equal(loadhkl(out/"data.hkl")[0], [1,1,1,100,1,0])
    obs.write_text("1 2 3 120 2 -2\n2 4 1 120 2 1\n3 -1 -2 22 1 1\n")
    out = tmp/"domains"
    run("prepare",ins,"--hkl",obs,"--hklf","5",*args,"--out-dir",out)
    arr = loadhkl(out/"data.hkl")
    assert np.array_equal(arr[:,5],[-2,1,1]) and np.array_equal(arr[0,:3],[1,3,2])
    assert json.loads((out/"observations.json").read_text())[0]["domain_ids"] == [1,0]
    run("prepare",ins,"--hkl",obs,"--hklf","5","--supercell","2,1,1","--out-dir",tmp/"none",ok=False)
print(f"{len(cases)} dual transformations, metric/ADP/complex-F invariants, P1, SU, basis cards and HKLF5 passed")

