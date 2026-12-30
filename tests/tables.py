"""Validate custom periodic bond orbits and geometry CIF codes with Gemmi."""
import csv,io,json,math,subprocess,sys,tempfile
from pathlib import Path
import gemmi as g
import numpy as np
exe=Path(sys.argv[1]).resolve()
root=Path(__file__).resolve().parents[1]
def invoke(*args,error=False):
    res=subprocess.run([exe,*args,"--fail-on","none"],text=True,capture_output=True)
    assert res.returncode==(2 if error else 0),(res.stderr,res.stdout[:500])
    return res.stdout
def result(*args):return json.loads(invoke(*args,"--json"))["reports"][0]

def check_tables(path):
    table=g.cif.read_string(invoke("table",path,"--items","all","--format","cif")).sole_block()
    model=g.make_small_structure_from_block(table)
    sites={s.label:s.fract for s in model.sites}
    ops=[g.Op(o) for o in table.find_values("_space_group_symop_operation_xyz")]
    def loc(label,code):
        p=sites[label]
        if code not in (".","?"):
            n,shift=code.split("_")
            p=g.Fractional(*(np.array(ops[int(n)-1].apply_to_xyz([p.x,p.y,p.z]))+[int(c)-5 for c in shift]))
        return model.cell.orthogonalize(p)
    counts=[]
    for kind,value,lab in (("bond","_distance","12"),("angle","","123"),("torsion","","1234"),
             ("contact","_distance","12"),("hbond","_distance_dh","dh"),("hbond","_distance_ha","ha"),("hbond","_distance_da","da"),("hbond","_angle_dha","dha")):
        prefix="_geom_"+kind
        fields=["_atom_site_label_","_site_symmetry_"]
        target=list(table.find_values(prefix+value))
        if not target:continue
        rows=[list(table.find_values(prefix+field+k)) for k in lab for field in fields]
        assert all(len(r)==len(target) for r in rows)
        for i,val in enumerate(target):
            p=[loc(g.cif.as_string(rows[j][i]),rows[j+1][i]) for j in range(0,len(rows),2)]
            actual=p[0].dist(p[1]) if len(p)==2 else math.degrees((g.calculate_angle if len(p)==3 else g.calculate_dihedral)(*p))
            prec=len(val.split("(")[0].split(".")[-1]) if "." in val else 0
            d=abs((actual-g.cif.as_number(val)+180)%360-180)
            assert d<=.5001*10**-prec+1e-8,(prefix,i,val,actual)
        counts.append((kind+value,len(target)))
    assert counts[0][0]=="bond_distance" and counts[1][0]=="angle"
    print(path.name,counts)

with tempfile.TemporaryDirectory() as tmp:
    folder=Path(tmp)
    x=folder/"ionic.cif"
    x.write_text("""data_r
_cell_length_a 5.640
_cell_length_b 5.640
_cell_length_c 5.640
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_space_group_name_H-M_alt 'F m -3 m'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Na1 Na 0 0 0
Cl1 Cl .5 .5 .5
""")
    radius=folder/"ion.json"
    radius.write_text('{"Na-Cl":2.7,"Na":1.64}')
    items=list(csv.DictReader(io.StringIO(invoke("list","radii","--bond-radii",radius,"--include","Na,Cl","--format","csv"))))
    assert len(items)==2 and float(next(r for r in items if r["Element"]=="Na")["Covalent_A"])==1.64
    first=result("geometry",x)
    assert first["metrics"]["bonds_cell"]==24 and first["metrics"]["network_dimension"]==3
    blocked=result("geometry",x,"--bond-radii",radius)
    assert blocked["metrics"]["network_dimension"]==0 and not blocked["data"]["bonds"]
    t=first["data"]["bonds"][0]["b"]
    code=str(t["operation_index"])+"_"+"".join(str(5+i) for i in t["translation"])
    pair=f"Na1,Cl1@{code}"
    linked=result("geometry",x,"--bond-radii",radius,"--join",pair)
    assert linked["metrics"]["bonds_cell"]==24 and linked["data"]["connectivity_edits"][0]["changed_edges"]==24
    detached=result("geometry",x,"--detach",pair)
    assert detached["metrics"]["bonds_cell"]==0 and detached["metrics"]["network_dimension"]==0
    invoke("geometry",x,"--detach",pair,"--join",pair,error=True)
    print("Edited full orbit",pair,24)
    check_tables(x)
    for name in ("hklf4","hklf5"):
        path=root/"examples"/name/"model.cif"
        check_tables(path)
        v=result("list","bonds",path,"--hide-h","--include","N")
        assert v["data"]["bonds"] and all(any(row[k][0]=="N" for k in ("Atom1","Atom2")) and all(row[k][0]!="H" for k in ("Atom1","Atom2")) for row in v["data"]["bonds"])
        for fmt,marker in [("md","| Site |"),("tex",r"\begin{longtable}"),("html","<caption>")]:
            out=invoke("table",path,"--format",fmt,"--items","atoms,uij,bonds")
            assert marker in out,(fmt,out[:400])
