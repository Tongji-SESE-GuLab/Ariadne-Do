"""CCP4 MTZ, XDS, Scalepack and CSV interchange against independent readers."""
import csv
import io
import json
import struct
import subprocess
import sys
import tempfile
from pathlib import Path
import gemmi as g
import numpy as np

exe=Path(sys.argv[1]).resolve()
def cmd(*args,code=0):
    p=subprocess.run([exe,"xprep",*args],capture_output=True)
    assert p.returncode==code,(args,p.returncode,p.stderr[:800],p.stdout[:800])
    return p.stdout
def rows(path,*args):
    s=cmd(path,*args,"--format","csv").decode()
    return np.array([[float(row[k]) for k in ["h","k","l","I","sigma","batch"]] for row in csv.DictReader(io.StringIO(s))])
def report(*args):
    return json.loads(cmd(*args,"--json"))["reports"][0]
def mtz(sg,cell):
    m=g.Mtz(with_base=True)
    m.spacegroup=g.find_spacegroup_by_name(sg)
    m.set_cell_for_all(g.UnitCell(*cell))
    d=m.add_dataset("Mo")
    d.wavelength=.71073
    return m
def save(m,path,labels,data):
    for x,y in labels:m.add_column(x,y)
    m.set_data(np.array(data,dtype=np.float32))
    m.write_to_file(str(path))
def test(p):
    cell=[11,12,13,90,90,90]
    m=mtz("P 21 21 21",cell)
    a=p/"paired.mtz"
    save(m,a,[("IMEAN","J"),("SIGIMEAN","Q"),("I(+)","K"),("SIGI(+)","M"),("I(-)","K"),("SIGI(-)","M")],
         [[1,2,3,46,1,32,3,60,4],[2,1,2,50,2,np.nan,np.nan,50,2],[3,3,2,-4,3,-4,3,np.nan,np.nan]])
    expected=np.array([[1,2,3,32,3,0],[-1,-2,-3,60,4,0],[-2,-1,-2,50,2,0],[3,3,2,-4,3,0]])
    np.testing.assert_allclose(rows(a),expected)
    np.testing.assert_allclose(rows(a,"--columns","IMEAN,SIGIMEAN")[:,3:5],[[46,1],[50,2],[-4,3]])
    assert report(a)["data"]["reflection_import"]["missing_values"]==2
    b=p/"different endian.mtz"
    raw=bytearray(a.read_bytes())
    end=(struct.unpack_from("<I",raw,4)[0]-1)*4
    raw[4:8]=raw[4:8][::-1]
    raw[8:10]=b"\x11\x11"
    for i in range(80,end,4):raw[i:i+4]=raw[i:i+4][::-1]
    b.write_bytes(raw)
    np.testing.assert_allclose(rows(b),expected)
    for ext in ["mtz","sca","xds","csv","hkl"]:
        out=p/f"新数据.{ext}"
        cmd(a,"-o",out)
        options=["--cell","11,12,13,90,90,90","--sg","19"] if ext in ("csv","hkl") else []
        np.testing.assert_allclose(rows(out,*options),expected,atol=1e-6)
        reduced=json.loads(subprocess.check_output([exe,"reduce",out,*options,"--json"]))["reports"][0]
        assert reduced["data"]["cell"]==cell and "reduction" in reduced["data"],ext
        if ext=="mtz":
            rt=g.read_mtz_file(str(out))
            assert rt.spacegroup.number==19 and rt.nreflections==3
            assert abs(rt.dataset(1).wavelength-.71073)<1e-8
            np.testing.assert_allclose(np.array(rt),np.array(m)[:,[0,1,2,5,6,7,8]],equal_nan=True)
    b.write_bytes(raw[:95])
    cmd(b,code=2)
    cmd(a,"--columns","fake,columns",code=2)
    for i,(sg,cell)in enumerate([
        ("P 1 1 2",[11,12,13,90,90,98]),("P 21 21 21",[11,12,13,90,90,90]),
        ("P 31 2 1",[12,12,13,90,90,120]),("R 3:H",[12,12,13,90,90,120]),("P 43 3 2",[10,10,10,90,90,90])
    ]):
        m=mtz(sg,cell)
        a=p/f"unmerged{i}.mtz"
        asu=g.ReciprocalAsu(m.spacegroup)
        indices=[];data=[]
        for j,h in enumerate([[-2,1,3],[1,2,-3],[4,-1,-2],[-1,2,-3],[5,2,1],[3,1,0],[0,-2,1]]):
            k,n=asu.to_asu(h,m.spacegroup.operations())
            data.append([*k,n,12+j,23+j,3])
            indices.append([*h,23+j,3,12+j])
        save(m,a,[("M/ISYM","Y"),("BATCH","B"),("I","J"),("SIGI","Q")],data)
        np.testing.assert_allclose(rows(a),indices)
        out=p/f"merge{i}.mtz"
        cmd(a,"--merge","--friedel","merge","-o",out)
        new=g.read_mtz_file(str(out))
        assert new.spacegroup.xhm()==m.spacegroup.xhm(), (sg,new.spacegroup.xhm())
        assert all(asu.is_in([int(v) for v in row[:3]]) for row in np.array(new))
    m=mtz("P 1",[11,12,13,90,90,90])
    m.add_column("Fobs","F")
    m.add_column("SIGFobs","Q")
    m.add_dataset("Cu").wavelength=1.5418
    b=p/"multi.mtz"
    save(m,b,[("Fobs","F"),("SIGFobs","Q")],[[1,2,3,4,1,2,.5]])
    cmd(b,code=2)
    np.testing.assert_allclose(rows(b,"--dataset","Cu"),[[1,2,3,4,2,0]])
    np.testing.assert_allclose(rows(b,"--dataset","1"),[[1,2,3,16,8,0]])

    x=p/"XDS_ASCII.HKL"
    x.write_text("""!FORMAT=XDS_ASCII    MERGE=FALSE    FRIEDEL'S_LAW=FALSE
!SPACE_GROUP_NUMBER= 1
!UNIT_CELL_CONSTANTS= 11 12 13 90 90 90
!X-RAY_WAVELENGTH= .71073
!NUMBER_OF_ITEMS_IN_EACH_DATA_RECORD=7
!ITEM_H=1
!ITEM_L=2
!ITEM_K=3
!ITEM_IOBS=4
!ITEM_SIGMA(IOBS)=5
!ITEM_ZD=6
!ITEM_ISET=7
!END_OF_HEADER
 1 3 2 320 1 2.5 1
 2 1 3 160 2 3.1 1
 1 1 1 40 3 4.2 1
 1 3 2 80 1 14.9 2
 2 1 3 40 1 14.2 2
 1 1 1 10 1 15 2
 2 3 1 -5 1 15 2
 2 2 1 200 -1 15 2
!END_OF_DATA
""")
    np.testing.assert_allclose(rows(x,"--dataset","1"),[[1,2,3,320,1,1],[2,3,1,160,2,1],[1,1,1,40,3,1]])
    r=report(x,"--batch-size","10","--scale-batches")
    assert r["metrics"]["observations"]==7 and r["metrics"]["negative_intensities"]==1
    assert len(r["data"]["reflection_import"]["rejected_sigma_rows"])==1
    assert abs(r["data"]["scales"][1]["I_scale"]-.25)<1e-6
    assert len(rows(x,"--merge","--scale-batches"))==4
    a=p/"original.sca"
    a.write_text("    1 P 1\n  1  0  0  0  1  0  0  0  1\n  0  0  0\n   0   0  -3   0   0   3    14 2 0  1    -1.8     1.3\n")
    np.testing.assert_allclose(rows(a,"--cell","11,12,13,90,90,90"),[[0,0,-3,-1.8,1.3,14]])
with tempfile.TemporaryDirectory(prefix="Ariadne 反射 ") as tmp:
    test(Path(tmp))
print("MTZ in both byte orders, five M/ISYM groups, F/I labels, XDS, scaling, Scalepack and CSV round trips passed")
