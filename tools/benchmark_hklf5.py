"""Time complete refinements from the executable or a live MCP session.

Every sample starts from the same supplied model. Output is written to a
new job and includes result.json, full covariance, tables and validation.
Timing stops after process exit or receipt of a complete JSON-RPC reply.
Run in a directory whose output path does not already exist.
"""
from pathlib import Path
import argparse,json,statistics,sys,subprocess,time,platform,shutil
from collections import Counter


def parse():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("executable",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--case",type=Path,default=Path(__file__).resolve().parents[1]/"examples"/"hklf5")
    p.add_argument("--backends",nargs="+",default=["cpu"])
    p.add_argument("--runs",type=int,default=5)
    p.add_argument("--mcp",action="store_true")
    p.add_argument("--prewarm-cuda",action="store_true",help="Measure startup with CUDA context initialization on the MCP handshake")
    p.add_argument("--alternate",action="store_true",help="Interleave backends instead of timing consecutive sessions")
    p.add_argument("--allow-external",action="store_true",help="Required to benchmark the installed AriadneXL bridge via MCP")
    p.add_argument("--keep",action="store_true",help="Keep all generated reports instead of the first per backend")
    return p.parse_args()


class Client:
    def __init__(self,exe,path,external,prewarm=False):
        cmd=[str(exe),"mcp","--root",str(path),"--allow-write"]
        if external:cmd.append("--allow-external")
        if prewarm:cmd.append("--prewarm-cuda")
        self.p=subprocess.Popen(cmd,text=True,stdin=subprocess.PIPE,stdout=subprocess.PIPE)
        self.serial=0
        self.call("initialize",dict(protocolVersion="2025-06-18",capabilities={},clientInfo=dict(name="ariadne-benchmark",version="1")))
        self.call("notifications/initialized",{},True)
        tools=self.call("tools/list",{})["tools"]
        assert any(t["name"]=="ariadne_refine" for t in tools)

    def call(self,kind,params,notification=False):
        self.serial+=1
        request={"jsonrpc":"2.0","method":kind,"params":params}
        if not notification:request["id"]=self.serial
        self.p.stdin.write(json.dumps(request)+"\n")
        self.p.stdin.flush()
        if not notification:
            msg=json.loads(self.p.stdout.readline())
            assert msg.get("id")==self.serial and "result" in msg,msg
            return msg["result"]

    def close(self):
        self.p.stdin.close()
        assert self.p.wait(timeout=20)==0


def main():
    a=parse()
    exe=a.executable.resolve()
    root=a.out.resolve()
    assert a.runs>=1 and a.backends and len(set(a.backends))==len(a.backends)
    assert set(a.backends)<={"cpu","cpu-mixed","cuda","cuda-mixed","ariadnexl","auto"}
    assert not a.prewarm_cuda or a.mcp, "--prewarm-cuda needs --mcp"
    root.mkdir(parents=True)
    for name in ["model.cif","overlap.hkl"]:shutil.copyfile(a.case/name,root/name)
    modes=a.backends
    flags=dict(path="model.cif",hkl="overlap.hkl",hklf=5,same_phase=True,domain_fractions="0.58962,0.41038",refine_fractions=True)
    args=["refine","model.cif","--hkl","overlap.hkl","--hklf","5","--same-phase","--domain-fractions","0.58962,0.41038","--refine-fractions","--json","--fail-on","none"]
    cases=([(i,b) for i in range(a.runs) for b in (modes if i%2==0 else modes[::-1])] if a.alternate else
           [(i,b) for b in modes for i in range(a.runs)])
    benchmark={"platform":platform.platform(),"interface":"MCP stdio" if a.mcp else "CLI",
               "case":"10.1107/S2414314624000889","inputs":flags,"samples":[],"summary":{}}
    startup=time.perf_counter_ns()
    client=Client(exe,root,a.allow_external,a.prewarm_cuda) if a.mcp else None
    if client:
        benchmark["startup_ms"]=(time.perf_counter_ns()-startup)*1e-6
        benchmark["prewarm_cuda"]=a.prewarm_cuda
        print("MCP startup",round(benchmark["startup_ms"],2),"ms",flush=True)
    baseline=None
    try:
        for i,b in cases:
            job=f"{b}-{i}"
            if client:
                t=time.perf_counter_ns()
                call=client.call("tools/call",dict(name="ariadne_refine",arguments=dict(**flags,out_dir=job,joint_backend=b)))
                elapsed=(time.perf_counter_ns()-t)*1e-6
                assert not call.get("isError"),call["structuredContent"]
                response=call["structuredContent"]
            else:
                cmd=[str(exe),*args,"--out-dir",job,"--joint-backend",b]
                t=time.perf_counter_ns()
                p=subprocess.run(cmd,cwd=root,capture_output=True)
                elapsed=(time.perf_counter_ns()-t)*1e-6
                assert p.returncode==0,(p.stderr[-1000:],p.stdout[-1800:])
                response=json.loads(p.stdout)
            r=response["reports"][0]
            v=r["data"]["calculation"]["summary"]
            assert v["success"] and v["jacobian_rank"]==v["n_parameters"]==632
            assert v["domain_fraction_status"]==["estimable","estimable"]
            assert r["metrics"]["observations"]==11492 and r["metrics"]["contributions"]==14574
            assert abs(v["domain_fractions"][0]-.58957812)<1e-6 and abs(v["objective"]-1089038.73)<.1
            actual=v["numeric_backend"]
            if b!="auto":assert actual in {"cpu":{"rust-cpu"},"cpu-mixed":{"rust-cpu-mixed"},"cuda":{"cuda-fp64"},"cuda-mixed":{"cuda-mixed"},"ariadnexl":{"cpp","numpy"}}[b]
            for file in ("analysis.cif","observations.csv","result.json","covariance.json","validation/report.html","validation/report.json"):
                assert (root/job/file).stat().st_size>0
            checked=json.loads((root/job/"validation/report.json").read_text())["reports"][0]
            found=Counter((f["id"],f["level"],f.get("type"),f.get("subject")) for f in checked["findings"])
            if baseline is None:baseline=found
            assert found==baseline,(found-baseline,baseline-found)
            perf=v.get("performance",{})
            rec=dict(index=i,backend=b,actual=actual,elapsed_ms=elapsed,objective=v["objective"],fractions=v["domain_fractions"],
                     su=v["domain_fraction_standard_uncertainties"],rank=v["jacobian_rank"],R1_gt=r["metrics"]["recomputed_R1_gt"],
                     alerts=checked["counts"],performance=perf,job_timing_ms=r["data"].get("job_timing_ms",{}))
            benchmark["samples"].append(rec)
            print(job,round(elapsed,3),"ms",round(perf.get("through_optimization_ms",0),2),"ms to convergence",
                  perf.get("operators",{}).get("plan_reused",""),flush=True)
            if not i or a.keep:(root/(job+".json")).write_text(json.dumps(response,indent=2))
            else:shutil.rmtree(root/job)
    finally:
        if client:client.close()
    for b in modes:
        samples=[s for s in benchmark["samples"] if s["backend"]==b]
        ts=[s["elapsed_ms"] for s in samples]
        reused=[s["elapsed_ms"] for s in samples if s["performance"].get("operators",{}).get("plan_reused")]
        benchmark["summary"][b]={"first_ms":ts[0],"median_ms":statistics.median(ts),"min_ms":min(ts),"max_ms":max(ts),
                                  "reused_plan_runs":len(reused),"reused_plan_median_ms":statistics.median(reused) if reused else None}
    print(json.dumps(benchmark["summary"],indent=2))
    (root/"timings.json").write_text(json.dumps(benchmark,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":main()
