"""Generate static data for the offline Rust engine, using Gemmi 0.7.5 (MPL-2.0)."""
import gemmi as g
import json, pathlib
dest=pathlib.Path(__file__).resolve().parents[1]/'assets'
assert g.__version__=='0.7.5'
# The ten reciprocal-space asymmetric units in CCP4 conventions.
asu_conditions=[
    "l>0 or (l=0 and (h>0 or (h=0 and k>=0)))",
    "k>=0 and (l>0 or (l=0 and h>=0))",
    "h>=0 and k>=0 and l>=0",
    "l>=0 and ((h>=0 and k>0) or (h=0 and k=0))",
    "h>=k and k>=0 and l>=0",
    "(h>=0 and k>0) or (h=0 and k=0 and l>=0)",
    "h>=k and k>=0 and (k>0 or l>=0)",
    "h>=k and k>=0 and (h>k or l>=0)",
    "h>=0 and ((l>=h and k>h) or (l=h and k=h))",
    "k>=l and l>=h and h>=0",
]
groups=[]
for sg in g.spacegroup_table():
    groups.append(dict(n=sg.number,ccp4=sg.ccp4,asu=asu_conditions.index(g.ReciprocalAsu(sg).condition_str()),basis24=sg.basisop.rot,hm=sg.xhm(),base=sg.hm,short=sg.short_name(),hall=sg.hall,reference=sg.is_reference_setting(),system=sg.crystal_system_str(),point=sg.point_group_hm(),laue=sg.laue_str(),centering=sg.centring_type(),centro=sg.is_centrosymmetric(),sohncke=sg.is_sohncke(),ops=[op.triplet() for op in sg.operations()]))
elements={}
# Values of f' and f" tabulated at common anode wavelengths. Element data are in e and A.
waves=[0.51350,0.55941,0.56087,0.70930,0.71073,0.71359,0.895,1.0,1.34139,1.54056,1.54178,1.54439,1.78897,1.93735,2.29090]
for n in list(range(1,119))+['D']:
    e=g.Element(n)
    elements[e.name]=dict(z=e.atomic_number,mass=e.weight,metal=e.is_metal,cov=e.covalent_r,vdw=e.vdw_r,it=[*e.it92.a,*e.it92.b,e.it92.c] if e.it92 else None,disp=[[w,*g.cromer_liberman(e.atomic_number,12398.41984332/w)] for w in waves] if 3<=e.atomic_number<=92 else [])
for name,data in [('groups',groups),('elements',elements)]:
    (dest/(name+'.json')).write_text(json.dumps(data,separators=(',',':'),allow_nan=False)+'\n')
    print(name,len(data))
