"""Analytic and independent numerical checks for geometry and error propagation."""
import sys, subprocess, json
from pathlib import Path
import numpy as np

exe = Path(sys.argv[1]).resolve()
def crystal(sites, sg="P 1", a="10.00(2)", b="10", c="10", beta="90"):
    return f"""data_analytic
_cell_length_a {a}
_cell_length_b {b}
_cell_length_c {c}
_cell_angle_alpha 90
_cell_angle_beta {beta}
_cell_angle_gamma 90
_space_group_name_H-M_alt '{sg}'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
{sites}
"""
def calc(cif, cmd, atoms, other=None, expected=0):
    args=[exe,cmd,"-","--json","--atoms",atoms]
    if other:args+=["--with",other]
    p=subprocess.run(args,input=cif.encode(),capture_output=True)
    assert p.returncode==expected, (p.stdout[-600:],p.stderr)
    return json.loads(p.stdout)["reports"][0]
def near(val,exp,tol=2e-7):
    assert np.allclose(val,exp,rtol=tol,atol=tol), (val,exp)

cif=crystal("""C1 C 0.100(1) 0.100(1) 0.100(1)
C2 C 0.250(2) 0.100(1) 0.100(1)
C3 C 0.250(2) 0.250(1) 0.100(1)
C4 C 0.400(3) 0.250(1) 0.100(1)
C5 C 0.250(2) 0.250(1) 0.400(1)
C6 C 0.250(2) 0.100(1) 0.400(1)""")
r=calc(cif,"measure","C1,C1@1_655")
near(r["metrics"]["distance_A"],10)
near(r["metrics"]["distance_A_su"],.02)
near(r["data"]["uncertainty"]["distance_A"]["su_coordinate"],0.)
near(calc(cif,"measure","C1,C2")["metrics"]["distance_A_su"],np.sqrt(.01**2+.02**2+.003**2))
inv=crystal("C1 C 0.100(1) 0 0","P -1")
near(calc(inv,"measure","C1,C1@2_555")["metrics"]["distance_A_su"],np.hypot(.02,.004))
r=calc(cif,"measure","C1,C2,C3")
near(r["metrics"]["angle_deg"],90.)
near(r["metrics"]["angle_deg_su"],np.degrees(np.sqrt(2*(.01**2+.02**2))/1.5))
r=calc(cif,"measure","C1,C2,C3,C4")
near(abs(r["metrics"]["torsion_deg"]),180.)
near(r["metrics"]["torsion_deg_su"],np.degrees(.02/1.5))
r=calc(cif,"plane","C1,C2,C3,C4","C5,C6")
near(r["data"]["plane_distances_A"],[3.,3.])
xy=np.array([[1,1,1],[2.5,1,1],[2.5,2.5,1],[4,2.5,1]])
weights=np.array([[2.5,2.5,1],[2.5,1,1]])@np.linalg.pinv(xy)
near(r["data"]["plane_su"]["plane_distances_A"],.01*np.sqrt((weights**2).sum(axis=1)+1))
r=calc(cif,"line","C1,C2","C5,C6")
near(r["metrics"]["line_angle_deg"],90.)
near(r["metrics"]["line_separation_A"],3.)
r=calc(cif,"centroid","C1,C2,C3","C1@1_656,C2@1_656,C3@1_656")
near(r["metrics"]["slippage_A"],10.)
near(r["metrics"]["perpendicular_distance_A"],10.)
near(r["metrics"]["centroid_distance_A_su"],.02/np.sqrt(2))
near(r["metrics"]["centroid_distance_A"],np.sqrt(200))
for z in [0,.2]:
    t=np.arange(6)*np.pi/3
    coords=np.array([np.cos(t),np.sin(t),z*(-1.)**np.arange(6)]).T/10+.5
    model=crystal("\n".join(f"C{i} C "+" ".join(map(str,v)) for i,v in enumerate(coords)))
    ring=calc(model,"ring","C0,C1,C2,C3,C4,C5")["data"]["ring"]["cremer_pople"]
    near(ring["Q_A"],np.sqrt(6)*z)
    if z:near(abs(ring["theta_deg"]-90),90,2e-6)
    else:assert ring["theta_deg"] is None
calc(cif,"measure","C1,C1@1_655,C1@1_755,C3",expected=2)
# A general oblique cell. Independently propagate errors by Cartesian metric derivatives.
values=np.array([7.14,9.33,10.21,103.8,.02,.19,.08,.38,.17,.29])
sigmas=np.array([.02,.04,.03,.2,.001,.002,.003,.002,.003,.004])
def norm(v):
    a,b,c,beta=v[:4]
    dx,dy,dz=v[4:7]-v[7:10]
    return np.sqrt((a*dx)**2+(b*dy)**2+(c*dz)**2+2*a*c*np.cos(np.radians(beta))*dx*dz)
sd=np.linalg.norm([(norm(values+delta)-norm(values-delta))/.02 for delta in np.diag(sigmas*.01)])
r=calc(crystal("O1 O .020(1) .190(2) .080(3)\nO2 O .380(2) .170(3) .290(4)",a="7.14(2)",b="9.33(4)",c="10.21(3)",beta="103.8(2)"),"measure","O1,O2")
near(r["metrics"]["distance_A_su"],sd)
print("Analytic coordinate/cell errors, symmetry, wrapped torsion, oblique metric, line, plane, centroid and puckering passed")
