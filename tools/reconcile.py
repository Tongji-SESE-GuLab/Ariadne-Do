"""Exercise the archive-as-source and native-comparison paths through the CLI.

Validate occurrence provenance, precision, signed hkl and paired references.
This complements the blind-to-report process in evaluate.py.
"""
import argparse, json, time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
from evaluate import BASE,SPLITS,run,select,compare,KEYS,score,signatures,write_csv

def one(args,item,source):
    ident=item["pmcid"]
    base=args.inputs
    archive=source=="iucr"
    f=base/(ident+".html") if archive else base/"platon"/(ident+".chk")
    opts=["--rules","archive" if archive else "current","--mode","experiment","--deep","--reference",f,"--fcf",base/(ident+".fcf")]
    if archive:opts+=["--engine","checkcif"]
    r,version=run(args.exe,"report",base/(ident+".cif"),*opts)
    d=r["data"]
    c=d["comparison"]
    ref=d["reference"]["findings"]
    native=d["native_findings"] if archive else r["findings"]
    assert (not archive or r["findings"]==ref) and all(x["source"]=="rust" for x in native)
    assert [(v["code"],v["type"],v["level"]) for v in ref]==signatures(f)
    assert c["identity"]["article_doi_match"] is not False
    if archive:assert r["info"]["engine"]=="checkcif-import"
    for name,labels in KEYS.items():
        assert [c[name][k] for k in ("tp","fp","fn")]==compare(native,ref,labels,"ABCG"),(ident,name)
    assert [e['actual']for e in c['entries']if 'actual'in e]==list(range(1,len(native)+1))
    assert sorted(e['reference']for e in c['entries']if 'reference'in e)==list(range(1,len(ref)+1))
    assert c["differences"]==sum(row['review'] for row in c["entries"])
    q=c["quantities"]
    metrics=dict(imported=len(ref),predicted=len(native),**{"typed_"+k:c["typed"][k]for k in ("tp","fp","fn")},
      **{"object_"+k:c["object"][k]for k in ("tp","fp","fn")},comparable=q["comparable"],within_rounding=q["within_rounding"],
      outside_rounding=q["outside_rounding"],listed_hkl=c["listed_hkl_pairs"],review=c["differences"])
    for key in ["hand","value","object","partial_list","listed_hkl","text","reference_only","actual_only","level","type"]:
        metrics["change_"+key]=sum(key in e["changes"] for e in c["entries"])
    for key in ["matches","literal_matches","actual_listed","reference_listed"]:
        metrics["hkl_"+key]=sum(e.get("reflections",{}).get(key,0) for e in c["entries"])
    metrics["pairs_with_hand"]=sum("chirality" in e for e in c["entries"])
    by_code={}
    for code in {f["code"] for f in native+ref}:
        a=[f for f in native if f["code"]==code]
        b=[f for f in ref if f["code"]==code]
        cnt=Counter(predicted=len(a),imported=len(b),cases=1,reported_cases=int(bool(b)),calculated_cases=int(bool(a)))
        for key in ["typed","object"]:
            tp,fp,fn=compare(a,b,KEYS[key],"ABCG")
            cnt.update({key+"_tp":tp,key+"_fp":fp,key+"_fn":fn})
        by_code[code]=cnt
    for key in ("typed_tp","typed_fp","typed_fn","object_tp","object_fp","object_fn","imported","predicted"):
        assert sum(v[key] for v in by_code.values())==metrics[key]
    flags=[]
    for row in c['entries']:
        if not row['review'] and not row.get("quantity") and not row.get("reflections") and not row.get("chirality"):continue
        actual=native[row["actual"]-1] if "actual"in row else {}
        baseline=ref[row["reference"]-1] if "reference"in row else {}
        q=row.get("quantity",{})
        flags.append(dict(pmcid=ident,source=source,split=item["split"],code=row["code"],review=row["review"],
             changes=" ".join(row["changes"]),actual=row.get("actual"),reference=row.get("reference"),
             actual_type=actual.get("type"),reference_type=baseline.get("type"),actual_level=actual.get("level"),
             reference_level=baseline.get("level"),actual_object=actual.get("object"),reference_object=baseline.get("object"),
             metric=q.get("metric"),unit=q.get("unit"),value=q.get("actual"),reference_value=q.get("reference"),
             diff=q.get("difference"),tolerance=q.get("rounding_tolerance"),reference_line=baseline.get("line"),
             hkl=json.dumps(row.get("reflections"),ensure_ascii=False),actual_message=actual.get("message"),reference_message=baseline.get("message")))
    return (dict(pmcid=ident,source=source,split=item["split"],version=version,doi=item["doi"],doi_match=c["identity"]["article_doi_match"],cell_match=c["identity"]["cell_compatible"],block_match=c["identity"]["block_name_match"],**metrics),flags,metrics,by_code)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("exe",type=Path)
    p.add_argument("--inputs",type=Path,default=BASE/"inputs")
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--jobs",type=int,default=3)
    p.add_argument("--split",nargs="+",choices=SPLITS,default=list(SPLITS))
    p.add_argument("--sources",nargs="+",choices=("platon","iucr"),default=["platon","iucr"])
    a=p.parse_args()
    a.exe=a.exe.resolve()
    a.out.mkdir(exist_ok=False,parents=True)
    rows=[];flags=[];failures=[]
    start=time.monotonic()
    totals={s:Counter()for s in a.sources}
    codes={}
    with ThreadPoolExecutor(a.jobs)as pool:
        work=[(x["pmcid"],s,pool.submit(one,a,x,s)) for x in select(a.split) if x["split"]!="excluded" for s in a.sources if s=="platon" or "report"in x]
        for ident,s,future in work:
            try:r,v,t,c=future.result()
            except Exception as exc:
                failures.append((ident,s,repr(exc)))
                print(ident,s,repr(exc)[:380],flush=True)
                continue
            rows.append(r);flags.extend(v)
            for name,counts in c.items():codes.setdefault((name,s),Counter()).update(counts)
            totals[s].update(t);totals[s]["structures"]+=1
    for s,metrics in totals.items():
        for k in ["typed","object"]:
            result=score([metrics[k+"_"+name] for name in ["tp","fp","fn"]])
            metrics[k+"_F1"]=result["F1"]
        print(s,dict(metrics))
    per_code=[]
    for (code,source),counts in sorted(codes.items()):
        row=dict(code=code,source=source,**counts)
        for key in ["typed","object"]:
            summary=score([counts[key+"_"+metric] for metric in ("tp","fp","fn")])
            for field in ("precision","recall","F1"): row[key+"_"+field]=summary[field]
        per_code.append(row)
    if per_code: write_csv(a.out/"by-code.csv",per_code)
    if rows:write_csv(a.out/"structures.csv",rows)
    if flags:write_csv(a.out/"differences-and-quantities.csv",flags)
    (a.out/"summary.json").write_text(json.dumps(dict(totals=totals,failures=failures),indent=2,ensure_ascii=False)+"\n")
    print("Elapsed",round(time.monotonic()-start,2),"s")
    if failures:raise SystemExit(f"{len(failures)} failed comparisons")
if __name__=="__main__":main()
