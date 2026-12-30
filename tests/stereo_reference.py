"""Compare tetrahedral CIP descriptors against RDKit with independent bond-order assignment."""
import sys
import gemmi
from rdkit import Chem
from rdkit.Chem import rdDetermineBonds
from pathlib import Path
import subprocess, json

def compare(exe,path):
    b=next(b for b in gemmi.cif.read_file(str(path)) if b.find_loop('_atom_site_label'))
    c=gemmi.UnitCell(*(gemmi.cif.as_number(b.find_value('_cell_'+tag)) for tag in ['length_a','length_b','length_c','angle_alpha','angle_beta','angle_gamma']))
    rows=list(b.find('_atom_site_',['label','type_symbol','fract_x','fract_y','fract_z']))
    xyz=Chem.Conformer(len(rows))
    atom={}
    mol=Chem.RWMol()
    for label,symbol,x,y,z in rows:
        a=Chem.Atom(gemmi.Element(symbol).atomic_number)
        a.SetProp('site',label)
        i=mol.AddAtom(a)
        atom[label]=i
        xyz.SetAtomPosition(i,c.orthogonalize(gemmi.Fractional(*map(gemmi.cif.as_number,[x,y,z]))).tolist())
    for x,y in b.find('_geom_bond_',['atom_site_label_1','atom_site_label_2']):
        mol.AddBond(atom[x],atom[y],Chem.BondType.SINGLE)
    mol.AddConformer(xyz)
    mol=mol.GetMol()
    rdDetermineBonds.DetermineBondOrders(mol,charge=0,embedChiral=False)
    Chem.SanitizeMol(mol)
    Chem.AssignStereochemistryFrom3D(mol)
    Chem.AssignCIPLabels(mol)
    cip={a.GetProp('site'):a.GetProp('_CIPCode') for a in mol.GetAtoms() if a.HasProp('_CIPCode')}
    out=subprocess.check_output([exe,'stereo',path,'--json','--fail-on','none'])
    centers=json.loads(out)['reports'][0]['data']['stereocentres']
    direct={x['atom']:x['descriptor'] for x in centers}
    print(path.stem,cip,'Δ',[(k,cip.get(k),direct.get(k))for k in sorted(cip.keys()|direct.keys()) if direct.get(k)!=cip.get(k)])
    return cip,direct

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe",type=Path)
    parser.add_argument("--inputs",type=Path,default=Path(__file__).resolve().parents[1]/"benchmark/inputs")
    a=parser.parse_args()
    n=0
    for code in ("PMC4051101","PMC12810270","PMC10088326"):
        cip,direct=compare(a.exe,a.inputs/(code+".cif"))
        assert cip==direct and cip,code
        n+=len(cip)
    assert n==11
    print(n,"of",n,"stereocentres agree with RDKit")
