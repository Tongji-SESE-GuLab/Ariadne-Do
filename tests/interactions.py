"""Physical image identities, parallel neighbours, D-H...A graph and embedded HKL."""
from pathlib import Path
import json,subprocess,sys

exe=Path(sys.argv[1]).resolve()

def calc(rows,cell=(10,10,10),sg='P 1',extra='',command='geometry',error=False):
    cif=f"""data_repeat
_cell_length_a {cell[0]}
_cell_length_b {cell[1]}
_cell_length_c {cell[2]}
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_space_group_name_H-M_alt '{sg}'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
{rows}
{extra}
"""
    p=subprocess.run([exe,command,'-','--mode','experiment','--json','--fail-on','none'],input=cif,text=True,capture_output=True)
    assert p.returncode==2*int(error),(p.stdout[-300:],p.stderr)
    r=json.loads(p.stdout)['reports'][0]
    assert r['error']==error
    return r

def code(r,n):return [x for x in r['findings']if x['code']==f'PLAT{n:03}']

# A chain exists only after symmetry-related donors are joined to acceptors.
r=calc('O1 O 0.100(1) 0 0 1\nH1 H 0.400(1) 0 0 1',cell=('2.800(3)',10,10))
d=r['data'];q=d['hydrogen_bonds']
assert len(q)==1 and abs(q[0]['HA_A']-1.96)<1e-8 and q[0]['acceptor']['translation']==[1,0,0]
assert abs(q[0]['DA_su_A']-.003)<1e-9 and q[0]['intramolecular_ring_size'] is None
graph=d['hydrogen_bond_network']
assert graph['covalent_dimension']==0 and graph['with_classical']['dimension']==1
assert graph['with_classical']['components'][0]['translations']==[[1,0,0]]
assert not code(r,420) and not code(r,430)
# Distinct symmetry mate of a hydrogen is a valid second site.
r=calc('C1 C .216 0 0 1\nH1 H .106 0 0 1',sg='P -1')
hh=code(r,411)
assert len(hh)==1 and hh[0]['level']=='C' and abs(hh[0]['evidence']['distance_A']-2.12)<1e-8,hh
assert hh[0]['evidence']['b']['symop']=='-x,-y,-z'
# A special-position atom sees two equal-distance acceptors.
r=calc('O1 O .282 0 0 1\nO2 O 0 0 0 1\nC1 C .25 .32 .35 1\nH1 H .25 .42 .35 1',sg='P -1')
contact=code(r,430)
assert len(contact)==2 and all(x['level']=='B'for x in contact),contact
assert len(set(x['evidence']['b']['symop']for x in contact))==2
r=calc('O1 O .4 .4 .4 1\nH1 H .48 .4 .4 1')
assert len(code(r,420))==1 and code(r,420)[0]['level']=='B'
# Explicit metal-hydrogen contact in a water geometry, small M-O-H angle.
r=calc('Na1 Na .31 .1 .1 1\nO1 O .1 .1 .1 1\nH1 H .14 .18 .1 1\nH2 H .01 .1 .1 1',
  extra='loop_\n_geom_bond_atom_site_label_1\n_geom_bond_atom_site_label_2\n_geom_bond_distance\nNa1 H1 1.879(1)')
assert len(code(r,314))==1 and len(code(r,303))==1 and code(r,303)[0]['level']=='G'
# Embedded reflection records with trailing deposition tags. A damaged reflection still fails.
base='C1 C 0 0 0 1'
extra="_shelx_hkl_file\n;\n1 0 0 101 1\n2 0 0 28 2\n_computing_structure_solution 'direct methods'\n;"
r=calc(base,extra=extra,command='reflections')
assert r['metrics']['fcf_rows']==2 and not r['data']['reflection_import']['zero_terminator']
bad=extra.replace('2 0 0 28','bad 0 0 28')
r=calc(base,extra=bad,command='reflections',error=True)
assert 'invalid HKL row' in str(r['findings'])
assert calc(base,extra=bad)['metrics']['sites_asu']==1
print("Periodic H bonds, shared-site s.u., symmetry mates, metal-water angles, embedded-HKL separation OK")


# A special-position proton between two images of N1 must neither become
# an isolated hydrogen nor create a fictitious short N...N contact.
r=calc('N1 N .1308 0 0 1\nH1 H 0 0 0 1',sg='P -1',extra="""loop_
_geom_hbond_atom_site_label_D
_geom_hbond_atom_site_label_H
_geom_hbond_atom_site_label_A
_geom_hbond_site_symmetry_A
_geom_hbond_distance_DH
_geom_hbond_distance_HA
_geom_hbond_distance_DA
_geom_hbond_angle_DHA
N1 H1 N1 2_555 1.308(1) 1.308(1) 2.616(2) 180
""")
assert len(code(r,776))==1 and len(code(r,777))==2
assert not any(code(r,x)for x in [303,305,430])
bridge=r['data']['shared_protons'][0]
assert bridge['a']['operation_index']!=bridge['b']['operation_index'] and abs(bridge['AB_A']-2.616)<1e-8
r=calc("N1 N .1308 0 0 1\nH1 H 0 0 0 1")
assert code(r,305) and 'shared_protons' not in r['data']
print("Centred proton, distinct symmetry copies, unique donor control OK")

# A wrong acceptor translation, a wrapped row, and a triangle that cannot
# close regardless of symmetry. The original H-bond table is preserved.
r=calc("O1 O .2 0 0 1\nH1 H .3 0 0 1\nO2 O -.51 0 0 1",extra="""loop_
_space_group_symop_id
_space_group_symop_operation_xyz
7 x,y,z
loop_
_geom_hbond_atom_site_label_D
_geom_hbond_atom_site_label_H
_geom_hbond_atom_site_label_A
_geom_hbond_site_symmetry_A
_geom_hbond_distance_DH
_geom_hbond_distance_HA
_geom_hbond_distance_DA
_geom_hbond_angle_DHA
O1 H1 O2 7_555 1.00 1.90
2.90(1) 180
O1 H1 O2 7_555 1.00 1.90 3.50(1) 180
""")
a,b=r['data']['symmetry_code_review']
assert a['status']=='single_image' and a['input']=='7_555' and a['candidates'][0]['code']=='7_655' and not a['applied']
assert b['status']=='inconsistent_geometry' and abs(b['closure']['implied_DA_A']-2.9)<1e-8
assert code(r,707)[0]['line']==a['cif_line']+1 and code(r,707)[0]['level']=='A'
assert code(r,707)[0]['evidence']['computed']>7
print("Hydrogen-bond symmetry assignment, wrapped data, triangle closure OK")
