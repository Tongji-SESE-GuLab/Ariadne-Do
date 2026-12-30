"""Obtain public benchmark data or verify an existing offline dataset."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import tempfile
from urllib.parse import urlparse
from evaluate import BASE, DEFAULT_SPLITS, SPLITS, select

TYPES={"cif":(".cif",b"_atom_site_fract_x"),"hkl":(".fcf",b"_refln_index_h"),
       "report":(".html",b"checkcif/platon results")}

def get(args,case,key):
    url=case[key]
    info=urlparse(url)
    host="scripts.iucr.org" if key=="report" else "pmc-oa-opendata.s3.amazonaws.com"
    if info.scheme!="https" or info.netloc!=host:
        raise ValueError("Unexpected public input URL")
    extension,token=TYPES[key]
    path=args.inputs/(case["pmcid"]+extension)
    def validate(p):
        if token not in p.read_bytes().lower():
            raise ValueError(f"Unexpected {key} content in {path.name}")
    if path.is_file() or args.offline:
        validate(path)
        return
    with tempfile.TemporaryDirectory(dir=args.inputs) as tmp:
        part=Path(tmp)/"data"
        subprocess.run(["curl","--proto","=https","--proto-redir","=https","--connect-timeout","12",
                        "--max-time","90","--retry","3","-fsSL",url,"-o",str(part)],check=True)
        validate(part)
        path.hardlink_to(part)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs",type=Path,default=BASE/"inputs")
    p.add_argument("--split",choices=SPLITS,nargs="+",default=list(DEFAULT_SPLITS))
    p.add_argument("--reports",action="store_true",help="Include archived IUCr HTML where listed")
    p.add_argument("--offline",action="store_true",help="Read local data only")
    p.add_argument("--jobs",type=int,default=4)
    args=p.parse_args()
    if not args.offline:
        args.inputs.mkdir(exist_ok=True,parents=True)
    rows=select(args.split)
    errors=[]
    with ThreadPoolExecutor(args.jobs) as pool:
        jobs=[(r["pmcid"],key,pool.submit(get,args,r,key)) for r in rows for key in TYPES
              if key in r and (args.reports or key!="report")]
        for ident,key,future in jobs:
            try:
                future.result()
            except Exception as exc:
                print(ident,key,exc,flush=True)
                errors.append((ident,key))
    print(len(rows),"structures,",len(jobs)-len(errors),"valid inputs,",len(errors),"failures")
    if errors:raise SystemExit(1)
if __name__=="__main__":main()
