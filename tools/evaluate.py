"""Reproducible per-structure checkCIF scoring without network access.

python tools/evaluate.py target/release/ariadne-do --out verification/new
python tools/evaluate.py target/release/ariadne-do --out verification/new --split recent
"""
import argparse
import csv
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import subprocess
import time

BASE = Path(__file__).resolve().parents[1] / "benchmark"
DEFAULT_SPLITS = ("dev", "test", "excluded", "independent", "recent")
SPLITS = (*DEFAULT_SPLITS, "prospective", "calendar", "reserve")
KEYS = {"code": ("code",), "severity": ("code", "level"), "typed": ("code","level","type"),
        "subject": ("code", "level", "type", "subject"), "object": ("code","level","type","object")}

class Text(HTMLParser):
    def __init__(self):
        super().__init__()
        self.s = []
    def handle_data(self, data):
        self.s.append(data)

def signatures(path):
    raw = path.read_bytes().decode("utf-8", "replace")
    if path.suffix == ".html":
        section = re.split(r"(?i)checkcif/platon results</h3>", raw)[-1]
        parser = Text()
        parser.feed(re.split(r"(?i)</pre>\s*<hr\b",section)[0])
        text = "".join(parser.s)
    else:
        text = raw.split("ALERT_Level and ALERT_Type Summary")[0]
    def code(s):
        return "PLAT"+s if s.isnumeric() else s.replace("_","")
    return [(code(c),t,l) for c,t,l in re.findall(r"(?m)^\s*(?:\*+\s*)?([A-Z0-9_]+)_ALERT_(\d+)_([ABCG])\b",text)]

def run(exe, *args):
    res = subprocess.run([exe, *args, "--json", "--fail-on", "none"],stdout=subprocess.PIPE,
                         stderr=subprocess.PIPE,timeout=300)
    if res.returncode or not res.stdout:
        raise ValueError(f"{args} returned {res.returncode} {res.stderr[:200]!r} {res.stdout[:700]!r}")
    doc = json.loads(res.stdout)
    reports = doc["reports"]
    if len(reports)!=1 or reports[0]["error"]:
        raise ValueError(f"Expected a single report for {args}")
    return reports[0],doc["version"]

def score(t):
    tp,fp,fn=t
    def ratio(p,q):
        return round(p/q,7) if q else None
    return {"TP":tp,"FP":fp,"FN":fn,"precision":ratio(tp,tp+fp),"recall":ratio(tp,tp+fn),
            "F1":ratio(2*tp,2*tp+fp+fn)}

def compare(pred,ref,labels,levels):
    def multiset(rows):
        return Counter(tuple(f.get(k,"") for k in labels) for f in rows if f["level"] in levels)
    p=multiset(pred)
    r=multiset(ref)
    return [(p&r).total(),(p-r).total(),(r-p).total()]

def evaluate(x,args):
    ident=x["pmcid"]
    if not re.fullmatch(r"PMC\d+",ident):raise ValueError(ident)
    root=args.inputs
    modern="report" not in x
    target="platon" if modern else "iucr"
    refpath=root/"platon"/(ident+".chk") if modern else root/(ident+".html")
    reference,version=run(args.exe,"read",refpath)
    ref=reference["findings"]
    if [(f["code"],f["type"],f["level"]) for f in ref]!=signatures(refpath):
        raise ValueError(f"{ident} independent parse mismatch")
    if "alerts" in x:
        keys=KEYS["subject"]
        if [[f[k] for k in keys] for f in ref]!=[[f[k] for k in keys] for f in x["alerts"]]:
            raise ValueError(f"Legacy reference differs from recovered report for {ident}")
    profiles=["current"] if modern else ["archive"]
    local=root/"platon"/(ident+".chk")
    if not modern and local.exists():
        local_doc,_=run(args.exe,"read",local)
        if [(f["code"],f["type"],f["level"]) for f in local_doc["findings"]]!=signatures(local):
            raise ValueError(f"{ident} independent local parse mismatch")
        if args.dual:profiles.append("current")
    else:
        local_doc=reference if modern else None
    result=dict(pmcid=ident,doi=x["doi"],split=x["split"],version=version,
                reference=target,authority=reference["info"],literal_signatures=len(ref),
                findings=ref,backends={})
    def record(name,actual,truth,comparison):
        entries=actual["findings"]
        scores={axis:{levels:compare(entries,truth,keys,levels) for levels in ("ABCG","ABC","AB","A","B","C","G")}
                for axis,keys in KEYS.items()}
        fields=("Fc_R1_gt","fcf_R1_2sigma","R1_gt","Fc_GoF","fcf_GoF","GoF","Fc_wR2","fcf_wR2",
                "wR_ref","Fc_vs_file_R","Fc_R1_gt_count","sites_asu","fcf_rows","observed_coverage","map_min","map_max")
        result["backends"][name]=dict(reference=comparison,scores=scores,alerts=entries,
                metrics={k:actual["metrics"][k] for k in fields if k in actual["metrics"]})
    if not modern and local_doc:
        record("platon",local_doc,ref,"iucr")
    for profile in profiles:
        # Only the structure and reflection file enter the native process.
        calc,_=run(args.exe,"check",root/(ident+".cif"),"--fcf",root/(ident+".fcf"),
                   "--mode","experiment","--rules",profile,"--deep")
        if calc["info"].get("engine")!="rust" or any(f.get("source")!="rust" for f in calc["findings"]):
            raise ValueError(f"{ident} invalid native provenance")
        if profile=="current" and local_doc:
            result["platon_reference"]=local_doc["findings"]
            record("rust-current",calc,local_doc["findings"],"platon")
        else:record("rust-archive",calc,ref,target)
    return result

def write_csv(path,rows):
    with path.open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def aggregate(dst,results):
    counts=defaultdict(lambda:[0,0,0])
    details=[]
    cases=[]
    samples=Counter()
    for row in results:
        for backend,report in row["backends"].items():
            split=row["split"]
            source=report["reference"]
            samples[(split,backend,source)]+=1
            for method,scores in report["scores"].items():
                for level,values in scores.items():
                    total=counts[split,backend,source,method,level]
                    for i,v in enumerate(values):total[i]+=v
            truth=row.get("platon_reference") if source=="platon" else row["findings"]
            cases.append(dict(pmcid=row["pmcid"],doi=row["doi"],split=split,backend=backend,reference=source,
                              **score(report["scores"]["severity"]["ABCG"])))
            for f_list,label in [(truth,"reference"),(report["alerts"],"prediction")]:
                for i,f in enumerate(f_list,1):
                    details.append(dict(pmcid=row["pmcid"],split=split,backend=backend,reference=source,
                            side=label,occurrence=i,code=f["code"],type=f["type"],level=f["level"],
                            subject=f["subject"],object=f.get("object",""),quantity=json.dumps(f.get("quantity"),ensure_ascii=False),message=f["message"],details="\n".join(f.get("details",[]))))
    rows=[]
    for (split,backend,source,method,level),values in counts.items():
        entry=dict(split=split,n=samples[split,backend,source],backend=backend,reference=source,
                   matching=method,levels=level,**score(values))
        rows.append(entry)
        if method=="severity" and level=="ABCG":print(entry,flush=True)
    write_csv(dst/"scores.csv",rows)
    write_csv(dst/"occurrences.csv",details)
    write_csv(dst/"structures.csv",cases)
    (dst/"results.json").write_text(json.dumps(results,ensure_ascii=False,indent=1)+"\n",encoding="utf-8")
    print("Independent signature reads",len(results),sum(x["literal_signatures"] for x in results))

def select(splits):
    manifests = ["reference.json","additional.json","prospective.json"]
    for name in ("calendar","reserve"):
        if name in splits:manifests.append(name+".json")
    cases = [x for file in manifests
             for x in json.loads((BASE/file).read_text(encoding="utf-8")) if x["split"] in splits]
    if (not cases or len({x['doi'].lower() for x in cases})!=len(cases)
        or len({x["pmcid"] for x in cases})!=len(cases)
        or any(not re.fullmatch(r"PMC\d+",x["pmcid"]) for x in cases)):
        raise ValueError("Empty selection, repeated DOI or invalid PMCID")
    return cases

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("exe",type=Path)
    p.add_argument("--inputs",type=Path,default=BASE/"inputs")
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--split",choices=SPLITS,nargs="+",default=list(DEFAULT_SPLITS))
    p.add_argument("--dual",action="store_true",help="Also score current rules against locally produced PLATON output")
    p.add_argument("--jobs",type=int,default=3)
    args=p.parse_args()
    args.exe=args.exe.resolve()
    args.out.mkdir(exist_ok=False,parents=True)
    rows=select(args.split)
    results=[]
    failed=[]
    start=time.monotonic()
    with ThreadPoolExecutor(args.jobs)as pool:
        futures=[(x,pool.submit(evaluate,x,args))for x in rows]
        for row,future in futures:
            try:
                value=future.result()
                results.append(value)
            except Exception as e:
                print(row["pmcid"],str(e)[:500],flush=True)
                failed.append(row["pmcid"])
    if results:aggregate(args.out,results)
    print("Runtime in seconds",round(time.monotonic()-start,2))
    if failed:raise SystemExit("Incomplete, failed items: "+", ".join(failed))
if __name__=="__main__":main()
