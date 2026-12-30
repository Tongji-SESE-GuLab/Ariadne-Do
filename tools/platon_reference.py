"""Produce local reference reports on isolated copies of the public inputs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
from evaluate import BASE, DEFAULT_SPLITS, SPLITS, select

def one(args,row):
    name=row["pmcid"]
    target=args.inputs/"platon"
    dest=target/(name+".chk")
    def validate(f):
        body=f.read_bytes() if f.is_file() else b""
        if b"PLATON/CHECK-" not in body or not any(k in body for k in (
                b"ALERT_Level and ALERT_Type Summary", b"Congratulations !")):
            raise ValueError(f"Missing or incomplete report {name}")
    if dest.exists() or args.offline:
        validate(dest)
        return
    with tempfile.TemporaryDirectory(dir=target) as tmp:
        for ext in (".cif",".fcf"):
            shutil.copyfile(args.inputs/(name+ext),Path(tmp)/("sample"+ext))
        p=subprocess.run([args.platon,"-U","sample.cif"],cwd=tmp,stdin=subprocess.DEVNULL,
                         capture_output=True,timeout=args.timeout)
        if p.returncode:raise RuntimeError((p.returncode,p.stdout[-180:],p.stderr[-180:]))
        validate(Path(tmp)/"sample.chk")
        for ext in [".ckf",".chk"]:
            f=Path(tmp)/("sample"+ext)
            output=target/(name+ext)
            if f.is_file() and not output.exists():output.hardlink_to(f)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs",type=Path,default=BASE/"inputs")
    p.add_argument("--platon",default=os.environ.get("ARIADNE_PLATON","platon"))
    p.add_argument("--split",choices=SPLITS,nargs="+",default=list(DEFAULT_SPLITS))
    p.add_argument("--offline",action="store_true",help="Verify previously generated CHK files")
    p.add_argument("--jobs",type=int,default=3)
    p.add_argument("--timeout",type=int,default=120)
    args=p.parse_args()
    if not args.offline:
        exe=shutil.which(args.platon)
        if not exe:p.error("Provide --platon /absolute/path/to/platon")
        args.platon=Path(exe).absolute()
        (args.inputs/"platon").mkdir(exist_ok=True)
    rows=select(args.split)
    errors=[]
    with ThreadPoolExecutor(args.jobs) as pool:
        for name,future in [(r["pmcid"],pool.submit(one,args,r)) for r in rows]:
            try:
                future.result()
            except Exception as e:
                print(name,e,flush=True)
                errors.append(name)
    print(len(rows)-len(errors),"local PLATON reports,",len(errors),"failures")
    if errors:raise SystemExit(1)
if __name__=="__main__":main()
