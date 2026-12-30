"""Build the embedded alert index from native emission sites and development counts.

The table records presence of a calculation, not equivalence of all variants
or thresholds. Values are counts of occurrences, including repeated codes.
Run after editing a rule or refreshing the development comparisons.
"""
import argparse
import csv
import json
import re
from collections import defaultdict
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
ASSETS = BASE / "assets"


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


# Code ranges generated at runtime from table indices and conditionals.
# Each entry is reviewed against the emission site, not inferred from a
# reference report. Integer ranges include both ends.
computed = {
    "validation": """2 3 7 12-14 28 29 37-39 47 48 50 52-55 82 84 86-91 95-98
                     122 124 125 141-146 164 168 171-179 183-187 189-192 197-202
                     212 214-216 220-223 230-233 241-244 307 308 318-321 350-374
                     395-398 650 699 766 767 795-797 880-883 933 936 PUBL003 PUBL006 PUBL024""",
    "validation/directives": "167 195 823 824",
    "validation/cell": "130-140 159",
    "validation/deposition": "161-163 798 799",
    "validation/dictionary": "101-103",
    "validation/methyl": "390 391",
    "validation/aryl": "330-335",
    "contents": "787 788",
    "stereo": "791-793",
    "solvent": "601 605 606",
    "twin": "930 931",
    "interactions": "410-417 430-434",
    "interactions/protons": "777 778",
    "geometry": "480-482 701-708 711-718 721-728 741-748 751 754-757 770-775",
    "geometry/precision": "340-342",
    "diffraction": "905 906 910-912 921-923 926-928 950-958",
    "fourier": "971-976",
}

# Report::canonical assigns the external identifier to these local checks.
aliases = {
    "lattice": "119 121 126 150 SYMMG02",
    "model": "44 68 70 71 74 203 211 213 217 CELLZ01 CHEMW01",
    "engine": "901",
    "validation": "20 82 84 GOODF01 DIFMN01",
}


def expand(tokens):
    for item in tokens.split():
        if item[0].isdigit():
            ends = item.split("-")
            for n in range(int(ends[0]), int(ends[-1]) + 1):
                yield f"PLAT{n:03}"
        else:
            yield item


def inventory():
    known = {row["code"] for path in ("iucr_catalog.csv", "validation-codes.csv")
             for row in read_csv(ASSETS / path)}
    sources = defaultdict(set)
    for p in sorted((BASE / "rust").rglob("*.rs")):
        # Remove unit test examples and comments. Ignore alert readers,
        # which can quote any code without computing the corresponding test.
        s = re.split(r"#\[cfg\(test\)\]\s*mod tests", p.read_text())[0]
        s = re.sub(r"(?m)^\s*//.*$", "", s)
        file = p.relative_to(BASE).as_posix()
        for n in re.findall(r"\.plat(?:_id)?\(\s*(\d+)\s*,", s):
            sources[f"PLAT{int(n):03}"].add(file)
        for name in re.findall(r'\.(?:add|typed)\(\s*[^;"]{1,160}?,\s*"([A-Z]{3,7}\d{1,4})"\s*,', s):
            if name in known:
                sources[name].add(file)
    for mapping in computed, aliases:
        for stem, tokens in mapping.items():
            path = "rust/" + stem + ".rs"
            assert (BASE / path).is_file(), path
            for name in expand(tokens):
                sources[name].add(path)
    if set(sources) - known:
        raise ValueError(f"Missing type metadata for {sorted(set(sources) - known)}")
    return {code: dict(source=sorted(files)) for code, files in sorted(sources.items())}


def build(counts):
    data = inventory()
    seen = set()
    for row in read_csv(counts):
        name = row["code"]
        if not re.fullmatch(r"[A-Z]+\d+", name):
            continue
        if int(row["predicted"]) and name not in data:
            raise ValueError(f"{name} has no native source mapping")
        rec = data.setdefault(name, {"source": []})
        rec.setdefault("development", {})[row["source"]] = {
            k: int(row[k]) for k in ("cases", "reported_cases", "calculated_cases",
                                      "typed_tp", "typed_fp", "typed_fn", "object_tp", "object_fp", "object_fn")}
        if int(row["predicted"]):
            seen.add(name)
    print(f"{sum(bool(v['source']) for v in data.values())} source-mapped codes, {len(seen)} emitted in development")
    return json.dumps(data, sort_keys=True, ensure_ascii=False, separators=(",", ":")) + "\n"


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("counts", type=Path, nargs="?", default=BASE / "benchmark/verified/development/by-code.csv")
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    path = ASSETS / "native_rules.json"
    payload = build(args.counts)
    if args.check:
        if path.read_text() != payload:
            raise SystemExit("Rebuild the native rule inventory")
    else:
        path.write_text(payload)

