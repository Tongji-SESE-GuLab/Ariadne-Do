"""Check the geometry, displacement tensors and measured group identity in offline scenes."""
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import math
import numpy as np
import json
import sys

exe=Path(sys.argv[1]).resolve()
examples=Path(__file__).resolve().parents[1]/"examples"

def call(*args):
    p=subprocess.run([exe,*args],capture_output=True)
    assert p.returncode==0,(p.stderr[-300:],p.stdout[-300:])
    return p.stdout.decode()

def scene(*args):
    return json.loads(call("draw",*args,"--format","scene"))

def from_page(page):
    body=page.split('<script id="scene" type="application/json">',1)[1].split("</script>",1)[0]
    assert "<" not in body and ">" not in body and "http://" not in page and "https://" not in page
    return json.loads(body)

salt=examples/"NaCl.cif"
s=scene(salt,"--packing","--style","polyhedra")
assert s["input"]=="NaCl.cif"
assert s==from_page(call("view",salt,"--packing","--style","polyhedra"))
assert s["base_images"]==27 and len(s["polyhedra"])==14
assert len(s["bonds"])==84 and sum(1 for i,j,_ in s["bonds"] if j<s["base_images"])==54
assert all(len(v["neighbors"])==6 for v in s["polyhedra"])
assert all((i>=27)==n["coordination_image"] for i,n in enumerate(s["nodes"]))
ns=s["nodes"]
assert all(abs(v["volume_A3"]-4*2.82**3/3)<1e-9 for v in s["polyhedra"])
for i,j,d in s["bonds"]:
    assert abs(d-2.82)<1e-10
    assert abs(math.dist(ns[i]["p"],ns[j]["p"])-d)<1e-10
for n in ns:
    assert n["selector"] and n["atom"] in n["selector"]
    np.testing.assert_allclose(np.array(n["fractional"])@s["basis"],n["p"],atol=1e-12)
seq=["Na1@1_555","Cl1@49_544","Na1@145_555","Cl1@1_555"]
for count,metric,v in [(2,"distance_A",2.82),(3,"angle_deg",90.),(4,"torsion_deg",90.)]:
    data=json.loads(call("measure",salt,"--atoms",",".join(seq[:count]),"--json"))
    assert abs(data["reports"][0]["metrics"][metric]-v)<1e-10
f=examples/"hklf5"/"model.cif"
data=examples/"hklf5"/"overlap.hkl"
s=scene(f)
a=np.array(s["camera"])
np.testing.assert_allclose(a@a.T,np.eye(3),atol=1e-12)
assert abs(np.linalg.det(a)-1)<1e-12
assert len(s["nodes"])==106
for n in s["nodes"]:
    assert n["selector"]
    axes=np.array(n["axes"])
    np.testing.assert_allclose(axes.T@axes,n["U_cart"],atol=1e-12)
twin=scene(f,"--hkl",data,"--hklf","5","--style","reciprocal")
assert len(twin["nodes"])==14574
groups={}
# Fixed-width HKLF5 fields can be adjacent when a negative value fills the column.
lines=[[row[i:j] for i,j in ((0,4),(4,8),(8,12),(12,20),(20,28),(28,32))] for row in data.read_text().splitlines()]
for n in twin["nodes"]:
    raw=lines[n["line"]-1]
    assert [int(x)for x in raw[:3]]==n["hkl"] and abs(int(raw[5]))==n["domain"]
    np.testing.assert_allclose(np.array(n["hkl"])@twin["reciprocal_basis"],n["p"],atol=1e-12)
    groups.setdefault(n["group"],[]).append(n)
assert len(groups)==11492
for g in groups.values():
    terminal=lines[g[-1]["line"]-1]
    assert all(n["I_total"]==float(terminal[3]) and n["sigma"]==float(terminal[4]) and n["width"]==len(g) for n in g)
assert [(p["hkl"],p["domain"])for p in groups[813]]==[([1,2,0],2),([1,-2,0],1)]
with TemporaryDirectory() as wd:
    inp=Path(wd)/"test.cif"
    inp.write_text(salt.read_text().replace("Na1","Na</script><b>"))
    injected=from_page(call("view",inp,"--packing"))
    assert "Na</script><b>" in {t['atom'] for t in injected["nodes"]}
    inp.write_text(salt.read_text().replace("'F m -3 m'","'P -1'").replace("225","2")
                   .replace("Na1 Na+ 0 0 0","Na1 Na+ .1 .15 .27")
                   .replace("Cl1 Cl- .5 .5 .5","Cl1 Cl- .2 .38 .18")+
                   "\nloop_\n_space_group_symop_id\n_space_group_symop_operation_xyz\n7 'x,y,z'\n19 '-x-1,-y,-z'\n")
    s=scene(inp,"--packing")
    assert any("@19_" in n["selector"] for n in s["nodes"])
    for a,b in zip(s["nodes"],s["nodes"][1:]):
        result=json.loads(call("measure",inp,"--atoms",a["selector"]+","+b["selector"],"--json"))
        assert abs(result["reports"][0]["metrics"]["distance_A"]-math.dist(a["p"],b["p"]))<1e-10
print("Offline viewer · 54 NaCl cell bonds, 14 complete octahedra, 106 Cartesian tensors, nonsequential symmetry IDs, 11,492 grouped totals and 14,574 indexed contributions")

