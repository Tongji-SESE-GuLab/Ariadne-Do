"""Validate signatures, evidence provenance and IUCr help links against public archives."""
import argparse
import json
from pathlib import Path
import re
import subprocess
import tempfile

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("exe", type=Path)
p.add_argument("--inputs", type=Path)
a = p.parse_args()
exe = a.exe.resolve()
repo = Path(__file__).resolve().parents[1]


def catalog(*codes):
    doc = json.loads(subprocess.check_output([exe, "catalog", *codes, "--json"]))["reports"][0]
    rows = doc["data"]["catalog"]
    assert len(rows) == doc["metrics"]["matches"]
    return {r["code"]: r for r in rows}


table = catalog()
assert len(table) >= 600
assert sum(v["native_calculation"] for v in table.values()) >= 390
assert catalog("3", "PLAT232_ALERT_2_B", "strva_01", "PUBL_024") == {
    k: table[k] for k in ["PLAT003", "PLAT232", "STRVA01", "PUBL024"]}
assert catalog("PLAT23") == {k: v for k, v in table.items() if k.startswith("PLAT23")}
assert all(v["code"] == k and "help" in v for k, v in table.items())
assert table["PLAT232"]["native_calculation"]
assert table["PLAT232"]["development"]["platon"]["typed_tp"] > 0
for v in table.values():
    if v["native_calculation"]:
        assert v["inputs"] and v["source"] and all((repo / f).is_file() for f in v["source"])
    else:
        assert not v.get("source")
        assert all(d["calculated_cases"] == 0 for d in v.get("development", {}).values())
assert subprocess.run([exe, "catalog", "../notes"], capture_output=True).returncode == 2
with tempfile.TemporaryDirectory() as d:
    report = Path(d) / "check.txt"
    report.write_text("PLAT232_ALERT_2_B test\nPUBL_024_ALERT_1_A test\nSTRVA01_ALERT_4_C test\n")
    page = subprocess.check_output([exe, "read", report, "--format", "html", "--fail-on", "none"], text=True)
    for code in ["PLAT232", "PUBL024", "STRVA01"]:
        assert table[code]["help"] in page, code
print(len(table), "catalogue entries and source paths passed")
if a.inputs:
    checked = set()
    for f in a.inputs.glob("PMC*.html"):
        text = f.read_text(errors="replace")
        for help_path, code in re.findall(r'''makeHelpWindow\("([^"]+)"\)'>((?:[A-Z]+)_?[0-9]+)_ALERT''', text):
            code = code.replace("_", "")
            assert table[code]["help"] == "https://journals.iucr.org/services/cif/checking/" + help_path, (code, help_path)
            checked.add(code)
    print(len(checked), "different help links agree with the archive")

