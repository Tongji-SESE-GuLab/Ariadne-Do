"""Occurrence identity, references and editable CIF reply forms, through the CLI."""
import csv, json, sys, subprocess, tempfile, time
from pathlib import Path

exe=Path(sys.argv[1]).resolve()
def run(*args,ok=True):
    p=subprocess.run([exe,*args,"--fail-on","none"],capture_output=True,text=True,timeout=60)
    assert p.returncode==(0 if ok else 2),(args,p.stdout[:600],p.stderr[:600])
    return p.stdout

def report(*args):
    return json.loads(run(*args,"--json"))["reports"][0]

with tempfile.TemporaryDirectory() as td:
    base=Path(td)
    a,b=base/"两条键长.chk",base/"compare.html"
    a.write_text("""# SpaceGroup from Symmetry P 21/c Hall: -P 2ybc
230_ALERT_2_C O1 -- C3 5.450 s.u.
230_ALERT_2_C O2 -- C2 7.9 s.u.
793_ALERT_4_G Model chirality at C6 (centrosymmetric) S Verify
911_ALERT_3_C 2 missing reflections
  -3 4 -5, 1 0 2,
790_ALERT_4_G Centre of mass outside unit cell, residue #2
2 ALERT_Type_2 Test
""")
    b.write_text("""<html><meta name="DC.identifier" content="doi:10.1107/AD00000000">
<h3>checkCIF/PLATON results</h3><pre>No syntax errors found
PLAT230_ALERT_2_C Diff C2 -- O2 8.2 su
PLAT230_ALERT_2_B Diff C3 -- O1 5.5 su
PLAT793_ALERT_4_G Chirality at C6 R
PLAT911_ALERT_3_C Missing between limits 0.600 2 Report
   3 -4 5, -1 0 -2,
PLAT790_ALERT_4_G Centre of Gravity not Within Unit-Cell: Resd.  # 2 Note
0 ALERT level A
1 ALERT level B
2 ALERT level C
2 ALERT level G
<hr>checkCIF publication errors<hr>
PUBL024_ALERT_1_A Review authors &lt;script&gt;
1 ALERT level A
</pre></html>""")
    out=base/"输出 文件"
    run("compare",a,b,"--out-dir",out)
    data=json.loads((out/"report.json").read_text())["reports"][0]
    q=data["data"]["comparison"]
    assert q["code"]["tp"]==5 and q["typed"]["tp"]==4
    assert q["entries"][0]["reference"]==2 and q["entries"][0]["quantity"]["within_rounding"]
    assert q["entries"][1]["quantity"]["difference"]<-.29
    assert q["entries"][2]["chirality"]=={"actual":"S","reference":"R"}
    assert q["entries"][3]["reflections"]["matches"]==2 and q["entries"][3]["reflections"]["literal_matches"]==0
    assert q["entries"][-1]["reference_section"]=="publication"
    html=(out/"report.html").read_text()
    assert "告警比对" in html and 'data-block="' in html and 'Review authors <script>' not in html
    assert report("read",out/"report.html")["data"]["comparison"]==q
    rows=list(csv.DictReader((out/"comparison.csv").open()))
    assert rows[0]["quantity.unit"]=="s.u." and rows[0]["reference"]=="2"
    assert rows[-1]["reference_message"]=="Review authors <script>"
    alerts=list(csv.DictReader((out/"alerts.csv").open()))
    assert alerts[0]["object"]=="C3+O1" and alerts[0]["metric"]=="rigid_bond_z"
    model=base/"sample.cif"
    orig=(Path(__file__).resolve().parents[1]/"examples/NaCl.cif").read_text()
    model.write_text(orig+"\n_journal_paper_doi 10.1107/AD00000000\n")
    cur=report("report",model,"--engine","checkcif","--reference",b)
    assert cur["info"]["engine"]=="checkcif-import" and cur["data"]["comparison"]["identity"]["article_doi_match"]
    assert len(cur["findings"])==6 and cur["data"]["native_findings"]==report("check",model)["findings"]
    answers=base/"answers.json"
    answers.write_text(json.dumps({"_vrf_PLAT230_rocksalt":["First","Second\n;line"],"_vrf_PUBL024_GLOBAL":"Author"}))
    reply=run("report",model,"--engine","checkcif","--reference",b,"--format","vrf","--responses",answers)
    assert reply.count("_vrf_PLAT230_rocksalt")==1 and "Second\n ;line" in reply and "RESPONSE: Author" in reply
    answers.write_text(json.dumps({"_vrf_PLAT230_rocksalt":"ambiguous"}))
    run("report",model,"--engine","checkcif","--reference",b,"--responses",answers,ok=False)
    model.write_text(orig+"\n_journal_paper_doi 10.1107/DIFFERENT\n")
    run("report",model,"--engine","checkcif","--reference",b,ok=False)
    assert report("compare",model,"--reference",b)["data"]["comparison"]["identity"]["article_doi_match"]==False
    run("report",model,"--engine","checkcif","--reference",a,ok=False)
    n=6000
    a.write_text(''.join(f'241_ALERT_2_C Test C{i} Check\n' for i in range(n)))
    b.write_text('<pre>'+''.join(f'PLAT241_ALERT_2_C Low C{i} Check\n' for i in reversed(range(n)))+'</pre>')
    t=time.perf_counter()
    many=report("compare",a,b)["data"]["comparison"]
    assert many["identified"]["tp"]==n and all(e["reference"]==n-i for i,e in enumerate(many["entries"]))
    print("typed, HKL, R/S, DOI, CSV, HTML, JSON, VRF and",n,"reverse-ordered sites in",round(time.perf_counter()-t,3),"s incl. JSON decoding")

with tempfile.TemporaryDirectory() as td:
    check=Path(td)/'orientation.chk'
    check.write_text("380_ALERT_4_G Incorrectly? Oriented X(sp2)-Methyl Moiety ..... C6A Check\n"
                     "380_ALERT_4_G Incorrectly? Oriented X(sp2)-Methyl Moiety ..... SP2 Check\n"
                     "2 ALERT level G\n")
    assert [f["object"]for f in report("read",check)["findings"]]==["C6A","SP2"]
