"""Analytical and finite-difference checks of full physical covariance."""
import copy
import json
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
import gemmi
import numpy as np

exe = Path(sys.argv[1]).resolve()
base = """data_correlated
_cell_length_a 10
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
C1 C 0.1 0.2 0.3
C2 C 0.25 0.2 0.3
"""
xyz = np.array([.1,.2,.3,.25,.2,.3])
parts = ["x", "y", "z"]
labels = ["C1","C2"]
def pack(c):
    return c[np.tril_indices(len(c))].tolist()

def document(c):
    return dict(schema="ariadne.physical-covariance/1",basis="fractional_xyz_cartesian_U",
                cell=[10,10,10,90,90,90],parameters=[a+"."+t for a in labels for t in parts],
                values=xyz.tolist(),lower=pack(c),elements={a:"C" for a in labels})

def query(cif, cov, cmd, *args, valid=True):
    with TemporaryDirectory() as td:
        f=Path(td)/"covariance.json"
        f.write_text(json.dumps(cov))
        p=subprocess.run([exe,cmd,"-","--covariance",f,"--json","--fail-on","none",*args],
                         input=cif.encode(),capture_output=True)
        assert p.returncode==(0 if valid else 2), (p.stderr,p.stdout[:600])
        r=json.loads(p.stdout)["reports"][0]
        assert r["error"]!=valid
        return r

for rho in [0.,-.98,.85,1.,-1.]:
    C=np.eye(6)*1.e-6
    C[0,3]=C[3,0]=rho*1.e-6
    doc=document(C)
    r=query(base,doc,"measure","--atoms","C1,C2")
    np.testing.assert_allclose(r["metrics"]["distance_A_su"],.01*np.sqrt(2-2*rho),atol=1e-10)
    r=query(base,doc,"measure","--atoms","C1,C1@1_655")
    assert r["metrics"]["distance_A_su"]==0.
    r=query(base.replace("'P 1'","'P -1'"),doc,"measure","--atoms","C1,C1@2_555")
    np.testing.assert_allclose(r["metrics"]["distance_A_su"],.02,atol=1e-12)

for mutation in ["shape","element","diag","bound","cell","name","duplicate","xyz","indefinite"]:
    doc=document(np.eye(6)*1e-6)
    if mutation=="shape":doc["lower"].pop()
    if mutation=="element":doc["elements"]["C2"]="O"
    if mutation=="diag":doc["lower"][0]*=-1
    if mutation=="bound":doc["lower"][1]=1e-4
    if mutation=="cell":doc["cell"][1]+=.01
    if mutation=="name":doc["parameters"][2]="C3.z"
    if mutation=="duplicate":doc["parameters"][2]="C1.x"
    if mutation=="xyz":doc["values"][3]+=.0001
    if mutation=="indefinite":
        for i in (1,3,4):doc["lower"][i]=-.8e-6
    query(base,doc,"measure","--atoms","C1,C2",valid=False)

doc=document(np.eye(6)*1e-6)
doc["unavailable"]=["C1.x"]
assert "distance_A_su" not in query(base,doc,"measure","--atoms","C1,C2")["metrics"]

cell=[10.,10.,10.,90.,106.,90.]
basis=np.array(gemmi.UnitCell(*cell).orth.mat)
recip=np.linalg.norm(np.linalg.inv(basis),axis=1)
B=basis@np.diag(recip)
def six(t):
    return np.array([t[0,0],t[1,1],t[2,2],t[0,1],t[0,2],t[1,2]])
def matrix(v):
    a,b,c,d,e,f=v
    return np.array([[a,d,e],[d,b,f],[e,f,c]])
u0=np.array([.033,.045,.021,.003,.001,-.005])
u1=np.array([.018,.028,.065,.001,.002,-.004])
atoms=base.replace("beta 90","beta 106").replace("0.25 0.2 0.3","0.243 0.25 0.355")
keys=["11","22","33","12","13","23"]
atoms+="loop_\n_atom_site_aniso_label\n"+"".join("_atom_site_aniso_U_"+x+"\n" for x in keys)
atoms+="C1 "+" ".join(map(str,u0))+"\nC2 "+" ".join(map(str,u1))+"\n"
cart=lambda t:six(B@matrix(t)@B.T)
values=np.array([.1,.2,.3,.243,.25,.355,*cart(u0),*cart(u1)])
G=np.random.default_rng(946).normal(size=(18,18))*1e-4
C=G@G.T
doc=document(C)
doc["parameters"] += [a+".U"+t+"_cart" for a in labels for t in keys]
doc["cell"]=cell
doc["values"]=values.tolist()
def metric(v):
    bond = basis@(v[3:6]-v[:3])
    u = bond/np.linalg.norm(bond)
    return np.array([np.linalg.norm(bond),u@(matrix(v[6:12])-matrix(v[12:]))@u])
grad=np.array([(metric(values+h)-metric(values-h))/(2e-7) for h in np.eye(18)*1e-7]).T
expect=np.diag(grad@C@grad.T)**.5
r=query(atoms,doc,"geometry")
b=r["data"]["rigid_bonds"][0]["projection"]
assert b["method"]=="full_physical_covariance"
np.testing.assert_allclose(b["sigma_A2"],expect[1],rtol=2e-8)
np.testing.assert_allclose(b["cross_variance_A4"],2*grad[1,:6]@C[:6,6:]@grad[1,6:],rtol=2e-7)
r=query(atoms,doc,"measure","--atoms","C1,C2")
np.testing.assert_allclose(r["metrics"]["distance_A_su"],expect[0],rtol=2e-8)
print("Full covariance: analytic correlated and anticorrelated pairs, shared symmetry, singular and invalid matrices, oblique Cartesian U and xyz cross terms passed")

