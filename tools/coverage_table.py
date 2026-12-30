"""Export editable rule provenance and historical counts without running any solver."""
import csv
import json
from pathlib import Path
import re

root = Path(__file__).resolve().parents[1]
assets = root / "assets"
types = {}
for source in ("iucr_catalog.csv", "validation-codes.csv"):
    with (assets / source).open(newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            types[row["code"]] = row["type"]
index = json.loads((assets / "native_rules.json").read_text(encoding="utf-8"))
fields = ["calculated_cases", "reported_cases", "typed_tp", "typed_fp", "typed_fn",
          "object_tp", "object_fp", "object_fn"]
refs = ["platon", "iucr"]


def help_url(code):
    prefix, n = re.fullmatch(r"([A-Z]+)(\d+)", code).groups()
    page = (code + ".html" if prefix == "PLAT" else
            "prefilter.html#" + prefix + "_" + n if len(n) == 3 else
            prefix + "_" + n + ".html")
    return "https://journals.iucr.org/services/cif/checking/" + page


target = root / "docs/alert-coverage.csv"
totals = [0, 0, 0]
with target.open("w", newline="", encoding="utf-8") as out:
    writer = csv.writer(out)
    writer.writerow(["code", "type", "native_source", "dev_emitted", "dev_typed_match",
                     "source_files", "help"] + [f"dev_{ref}_{k}" for ref in refs for k in fields])
    for code, kind in sorted(types.items()):
        item = index.get(code, {})
        files = item.get("source", [])
        dev = item.get("development", {})
        flags = [int(bool(files)), int(any(r["calculated_cases"] for r in dev.values())),
                 int(any(r["typed_tp"] for r in dev.values()))]
        totals = [s + v for s, v in zip(totals, flags)]
        writer.writerow([code, kind, *flags, " | ".join(files), help_url(code)] +
                        [dev.get(ref, {}).get(k, "") for ref in refs for k in fields])
print(f"{len(types)} codes. Sources {totals[0]}, emitted {totals[1]}, matched {totals[2]}.")

