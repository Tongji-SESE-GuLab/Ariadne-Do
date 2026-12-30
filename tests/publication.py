"""Check display rounding, symmetry-image labels and measured final geometry."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import tempfile

import gemmi as g
import numpy as np

EXAMPLES=Path(__file__).resolve().parents[1]/'examples'

def check(job,code=None):
    def read(name):return g.cif.read_file(str(job/name)).sole_block()
    ref,table=read("analysis.cif"),read("publication.cif")
    card=json.loads((job/"agent.json").read_bytes())
    assert card['publication']['sites']==len(list(ref.find_values('_atom_site_label')))
    assert list(ref.find_values('_atom_site_label'))==list(table.find_values('_atom_site_label'))
    for b in ref,table:
        if code:assert b.find_value('_refine_ls_hydrogen_treatment')==code,(code,b.find_value('_refine_ls_hydrogen_treatment'))
    width=max(map(len,(job/'publication.cif').read_text().splitlines()))
    assert width==card['publication']['max_line_width'] and width<=80,(width,job)
    model=g.make_small_structure_from_block(ref)
    printed=g.make_small_structure_from_block(table)
    assert len(printed.sites)==len(model.sites)
    sites={s.label:s.fract for s in model.sites}
    ops=[g.Op(g.cif.as_string(o)) for o in table.find_values("_space_group_symop_operation_xyz")]
    assert [o.triplet()for o in ops]==[g.Op(g.cif.as_string(o)).triplet()for o in ref.find_values('_space_group_symop_operation_xyz')]
    def loc(label,sym):
        p=sites[label]
        if sym not in (".","?"):
            n,shift=sym.split("_")
            p=g.Fractional(*(np.array(ops[int(n)-1].apply_to_xyz([p.x,p.y,p.z]))+[int(c)-5 for c in shift]))
        return model.cell.orthogonalize(p)
    def half_step(text):
        x=text.split('(')[0]
        return .50001*10**(-len(x.split('.')[-1]) if '.'in x else 0)
    for tag in ['atom_site_fract_x','atom_site_fract_y','atom_site_fract_z','atom_site_occupancy','atom_site_U_iso_or_equiv']+['atom_site_aniso_U_'+k for k in ['11','22','33','12','13','23']]:
        for old,new in zip(ref.find_values('_'+tag),table.find_values('_'+tag),strict=True):
            assert abs(g.cif.as_number(old)-g.cif.as_number(new))<=half_step(new)+2e-14,(tag,old,new)
            if '(' in old:assert '(' in new,(tag,old,new)
    counts={}
    for kind,value,lab in (("bond","_distance","12"),("angle","","123"),("torsion","","1234"),
             ("hbond","_distance_dh","dh"),("hbond","_distance_ha","ha"),("hbond","_distance_da","da"),("hbond","_angle_dha","dha")):
        prefix="_geom_"+kind
        fields=["_atom_site_label_","_site_symmetry_"]
        target=list(table.find_values(prefix+value))
        if not target:continue
        rows=[list(table.find_values(prefix+field+k)) for k in lab for field in fields]
        assert all(len(r)==len(target) for r in rows)
        for i,val in enumerate(target):
            p=[loc(g.cif.as_string(rows[j][i]),rows[j+1][i]) for j in range(0,len(rows),2)]
            actual=p[0].dist(p[1]) if len(p)==2 else math.degrees((g.calculate_angle if len(p)==3 else g.calculate_dihedral)(*p))
            d=abs((actual-g.cif.as_number(val)+180)%360-180)
            assert d<=half_step(val)+1e-7,(prefix,i,val,actual)
        counts[kind+value]=len(target)
    print(job.name,table.find_value('_refine_ls_hydrogen_treatment'),width,counts)
    return counts

def run(exe,job,kind,code):
    d=EXAMPLES/kind
    if kind=='hklf4':
        args=['solve',d/'data.hkl','--meta',d/'experiment.json','--phasing','patterson','--hydrogen','auto' if code=='refxyz' else 'riding','--joint-weights','0.1175,0.3892','--weight-units','absolute']
    else:
        args=['refine',d/'model.cif','--hkl',d/'overlap.hkl','--hklf','5','--same-phase','--refine-fractions','--joint-weights','reported']
    subprocess.run([exe,*args,'--out-dir',job,'--fail-on','none'],capture_output=True,check=True,timeout=90)
    counts=check(job,code)
    assert counts['bond_distance']>=8 and counts['torsion']>=2
    published=subprocess.run([exe,'evidence',job,'--topic','publication','--json','--fail-on','none'],capture_output=True,check=True)
    result=json.loads(published.stdout)['reports'][0]['data']
    assert result['publication']['hydrogen_treatment']==code
    if code=='constr':assert all(x['riding'] for x in result['hydrogen_treatment']['sites'])
    if code=='refxyz':assert all(x['independent_xyz'] and not x['independent_U'] for x in result['hydrogen_treatment']['sites'])
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('exe',type=Path)
    parser.add_argument('--jobs',nargs='*',type=Path)
    args=parser.parse_args()
    if args.jobs:
        for job in args.jobs:check(job)
    else:
        with tempfile.TemporaryDirectory()as tmp:
            for name,code in [('hklf4','refxyz'),('hklf4','constr'),('hklf5','noref')]:
                run(args.exe.resolve(),Path(tmp)/code,name,code)
