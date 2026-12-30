"""Independent unmerged F(h) with non-real scattering, anisotropic ADPs and
a non-orthogonal cell. Test exact repeat factorisation and broken periods."""
import itertools
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import gemmi
import numpy as np

exe = Path(sys.argv[1]).resolve()
rng = np.random.default_rng(2001)
cell = (16., 20., 25., 73., 82., 105.)
basis = np.array(gemmi.UnitCell(*cell).orth.mat)
R = np.linalg.inv(basis)
disp = {"C": .14+.43j, "Br": -1.23+2.14j}
positions = []
for i,j,k in itertools.product(range(2),range(4),range(2)):
    for x,y,z,el in [[.042,.103,.173,"C"], [.281,.168,.058,"Br"]]:
        positions.append((np.array([x+i/2,y+j/4,z+k/2]),el))
hkl = [tuple(h) for h in rng.integers(-9,10,(150,3)) if np.any(h)]
hkl += [(2,4,2),(-2,-4,-2),(2,4,2),(3,1,-1),(-1,1,1)]
h = np.array(hkl)
q = h@R
stol2 = np.sum(q*q, axis=1)/4
factors = {el: np.array([gemmi.Element(el).it92.calculate_sf(float(q2)) for q2 in stol2])+w for el,w in disp.items()}
U = np.array([[.022,.004,.002],[.004,.044,-.003],[.002,-.003,.029]])
B = basis @ np.diag(np.linalg.norm(R,axis=1))
text = "data_scatter\n" + "".join(f"_cell_{t} {v}\n" for t,v in zip(
    ["length_a","length_b","length_c","angle_alpha","angle_beta","angle_gamma"],cell))
text += """_space_group_name_H-M_alt 'P 1'
_diffrn_radiation_wavelength 0.71073
loop_
_atom_type_symbol
_atom_type_scat_dispersion_real
_atom_type_scat_dispersion_imag
C 0.14 0.43
Br -1.23 2.14
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
"""
anisotropic = "\nloop_\n_atom_site_aniso_label\n" + "".join("_atom_site_aniso_U_"+k+"\n" for k in ("11","22","33","12","13","23"))

with tempfile.TemporaryDirectory() as tmp:
    tmp = Path(tmp)
    model = tmp/"cell.cif"
    obs = tmp/"unmerged.hkl"
    obs.write_text("".join(f"{i:4}{j:4}{k:4}  150.00    2.00\n" for i,j,k in hkl))
    for change in ["none", "xyz", "thermal", "occupancy", "substitution", "vacancy"]:
        atoms = []
        tensors = []
        reference = np.zeros(len(h), dtype=complex)
        for index,(pos,el) in enumerate(positions):
            occ = .85 if el=="C" else 1.
            p=pos.copy()
            u=U.copy()
            if index==8:
                if change=="xyz": p[0] += 5e-8
                if change=="thermal": u[1,2]=u[2,1]=u[2,1]+.004
                if change=="occupancy": occ=.5
                if change=="substitution": el="Br"
                if change=="vacancy": continue
            ucart=B@u@B.T
            damp = np.exp(-2 * np.pi**2 * np.sum((q@ucart)*q, axis=1))
            reference += occ*factors[el]*np.exp(2j*np.pi*(h@p))*damp
            label=f"{el}{index+1}"
            atoms.append(" ".join(map(str,[label,el,*p,occ])))
            tensors.append(" ".join(map(str,[label,*np.diag(u),u[0,1],u[0,2],u[1,2]])))
        model.write_text(text + "\n".join(atoms) + anisotropic + "\n".join(tensors) + "\n")
        p=subprocess.run([exe,"reflections",model,"--hkl",obs,"--json","--full","--fail-on","none"], capture_output=True)
        assert p.returncode==0, (p.stdout[:800],p.stderr)
        r=json.loads(p.stdout)["reports"][0]
        rows=r["data"]["reflections"]
        assert [tuple(o['hkl']) for o in rows]==hkl
        kernel=r["data"]["structure_factor_kernel"]
        assert kernel["axial_repeats"]==([2,4,2] if change=="none" else [1,1,1]), (change,kernel)
        f=np.array([np.sqrt(o["Fc2_iam"])*np.exp(1j*np.deg2rad(o["phase_deg"])) for o in rows])/r["metrics"]["Fc_working_scale"]
        # Gemmi IT92 evaluates its coefficients in single precision.
        assert np.allclose(f,reference,rtol=3e-6,atol=4e-6), (change, np.max(np.abs(f-reference)))
        if change=="none":
            assert np.max(np.abs(f[np.any(h % [2,4,2],axis=1)]))==0.
            assert abs(abs(f[-5])-abs(f[-4]))>.01
        else:
            assert np.max(np.abs(f[np.any(h % [2,4,2],axis=1)]))>1e-6
        print(change, "ordered unmerged rows",len(f),"max complex error",float(np.max(np.abs(f-reference))))

