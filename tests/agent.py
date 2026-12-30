"""Exercise discovery, permission boundaries, branching and durable evidence.

The public HKLF5 job is really refined. No external programs are enabled.
"""
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from contextlib import contextmanager

exe = Path(sys.argv[1]).resolve()
example = Path(__file__).resolve().parents[1] / "examples" / "hklf5"
recipe = json.loads((example / "workflow.json").read_text())


@contextmanager
def server(root, write=False):
    args = [exe, "mcp", "--root", root, "--agent"]
    if write:
        args.append("--allow-write")
    with subprocess.Popen(args, text=True, stdin=subprocess.PIPE, stdout=subprocess.PIPE) as p:
        serial = 0

        def rpc(method, params, *, error=False):
            nonlocal serial
            serial += 1
            msg = dict(jsonrpc="2.0", id=serial, method=method, params=params)
            p.stdin.write(json.dumps(msg, ensure_ascii=False) + "\n")
            p.stdin.flush()
            response = json.loads(p.stdout.readline())
            assert response["id"] == serial and ("error" in response) == error, str(response)[:300]
            return response.get("error" if error else "result")

        def call(operation, *, fail=False, **args):
            r = rpc("tools/call", dict(name="ariadne_" + operation, arguments=args))
            v = r["structuredContent"]
            assert r["isError"] is fail and json.loads(r["content"][0]["text"]) == v, str(v)[:700]
            return v

        try:
            ack = rpc("initialize", {"protocolVersion": "2025-11-25", "capabilities": {},
                                     "clientInfo": {"name": "ariadne-review", "version": "1"}})
            assert ack["protocolVersion"] == "2025-11-25"
            p.stdin.write(json.dumps(dict(jsonrpc="2.0", method="notifications/initialized")) + "\n")
            p.stdin.flush()
            listed = {t["name"]: t for t in rpc("tools/list", {})["tools"]}
            assert len(listed) == 8 + int(write)
            assert listed["ariadne_workflow"]["annotations"]["readOnlyHint"] is (not write)
            assert ("ariadne_refine" in listed) == write
            assert "ariadne_geometry" not in listed
            assert rpc("tools/call", dict(name="ariadne_geometry",arguments={}),error=True)["code"] == -32602
            assert "ariadne_geometry" in {t["name"] for t in call("discover", query="geometry")["tools"]}
            assert call("discover",tool="ariadne_geometry")["direct"] is False
            call("discover",tool="ariadne_official",fail=True)
            call("workflow",steps=[dict(id="self",tool="workflow")],fail=True)
            yield call
        finally:
            p.stdin.close()
            assert p.wait(timeout=10) == 0


def run(root,home):
    for f in ["model.cif","overlap.hkl"]:
        shutil.copyfile(example/f,root/f)
    shutil.copyfile(example.parent/"NaCl.cif",root/"岩盐.cif")
    data = dict(path="model.cif",hkl="overlap.hkl",hklf=5)
    with server(root) as call:
        v=call("inspect",**data)["reports"][0]
        d=v["data"]["decision"]
        assert d["status"]=="needs_evidence" and not d["common_phase_confirmed"]
        assert "next" not in d and d["proposed"]["requires_server_option"]=="--allow-write"
        assert [v["metrics"][k] for k in ["observations","contributions","overlap_groups","negative_observations"]]==[11492,14574,3082,71]
        assert v["data"]["fraction_profile"]["design_rank"]==2
        call("workflow",**recipe,fail=True)
        assert not (root/"fit").exists()
        salt=(root/"岩盐.cif").read_text()
        d=call("inspect",text=salt)["reports"][0]["data"]["decision"]
        assert d["next"]["reuse_inputs"]==["text"] and "path" not in d["next"]["arguments"]
        steps=[dict(id="g",tool="ariadne_geometry",arguments=dict(path="岩盐.cif")),
               dict(id="table",tool="result",arguments=dict(section="atoms",limit=1),
                    bindings={"result_id":{"step":"g","artifact":"result_id"}})]
        table=call("workflow",steps=steps)["steps"][1]["page"]
        assert table["total"]==2 and table["next"]==1
        steps[0]["arguments"]["path"]="absent.cif"
        steps.append(dict(id="independent",tool="check",arguments=dict(path="岩盐.cif")))
        for cont,last in [(False,"skipped"),(True,"ok")]:
            r=call("workflow",steps=steps,continue_on_error=cont,fail=True)
            assert [x["status"] for x in r["steps"]]==["error","skipped",last]
            assert r["execution"]["outcome"]=="failed" and r["execution"]["errors"]==1
        call("workflow",steps=steps[::-1],fail=True)
        call("workflow",steps=steps[:1]*2,fail=True)
    with server(root,True) as call:
        opts=call("discover",tool="refine")["inputSchema"]["properties"]
        assert "pdf" not in opts and "ariadnexl" not in opts["joint_backend"]["enum"]
        skipped=json.loads(json.dumps(recipe))
        del skipped["steps"][0]["arguments"]["same_phase"]
        v=call("workflow",**skipped)
        assert v["status"]=="partial" and all(s["status"]=="skipped" for s in v["steps"][1:])
        assert v["execution"]["outcome"]=="blocked"
        assert v["steps"][1]["when"]=={"step":"inputs","state":"ready","matched":False}
        assert v["steps"][2]["unavailable_step"]=="fit"
        assert not (root/"fit").exists()
        corrupt=json.loads(json.dumps(recipe))
        corrupt["steps"][-1]["arguments"]["limit"]=0
        call("workflow",**corrupt,fail=True)
        assert not (root/"fit").exists()
        call("refine",**data,same_phase=True,joint_backend="ariadnexl",out_dir="blocked",fail=True)
        call("refine",**data,same_phase=True,out_dir="../outside",fail=True)
        v=call("workflow",**recipe)
        assert v["status"]=="complete",str(v)[:300]
        check,fit,row,cov,alerts=v["steps"]
        assert check["decision"]["status"]=="ready"
        assert fit["decision"]["rank"]==fit["decision"]["parameters"]==632
        assert fit["decision"]["converged"] and fit["decision"]["review"]=="inspect"
        assert fit["decision"]["converged_starts"]==4
        assert abs(fit["decision"]["domain_fractions"][0]-.58957812)<1e-6
        o=row["observation_evidence"][0]
        assert [x["input_row"] for x in o["components"]]==[1,2]
        assert math.isclose(o["Icalc"],sum(x["predicted_intensity"] for x in o["components"]),rel_tol=1e-10)
        assert len(cov["uncertainty"]["covariance"])==2
        assert len(alerts["findings"])==3 and all(f["level"] in "AB" for f in alerts["findings"])
        assert call("result",result_id=check["result_id"],section="profile_curve")["page"]["total"]==21
        call("workflow",**recipe,fail=True)
        trial=call("workflow",**json.loads((example/"weights.json").read_text()))
        assert trial["execution"]==dict(outcome="completed",succeeded=6,errors=0,conditions_not_met=2,unavailable=0)
        paired=trial["steps"][3]["decision"]
        assert paired["audit_groups_withheld"]==1139 and paired["selection"]["groups"]==1154
        assert paired["stable_direction"] is None and "amplitude_conflict" in paired["sensitivity_flags"]
        assert trial["steps"][6]["page"]["items"][0]["most_changed_group"]==813
        assert trial["steps"][7]["written"]["output"]=="reciprocal.html"
        assert trial["steps"][7]["when"]["matched"] and not trial["steps"][4]["when"]["matched"]
        assert (root/"reciprocal.html").is_file()
        weighted=json.loads((example/"article.json").read_text())
        result=call("workflow",**weighted)
        assert result["status"]=="complete"
        inputs,fitted,domains,overlap,projected,issues=result["steps"]
        assert inputs["reported_weighting"]["a"]==.05 and inputs["reported_weighting"]["b"]==2.5
        card=fitted["decision"]
        assert card["converged"] and card["converged_starts"]==5
        assert max(card["fraction_range_across_converged_starts"])<1e-6
        assert [round(v,4) for v in card["domain_fractions"]]==[.5896,.4104]
        assert round(card["R1_gt"],4)==.0575
        assert round(card["weighting"]["wR2"],4)==.1364
        assert round(card["weighting"]["GooF"],3)==1.070
        assert card["GooF_sigma"]>39
        assert domains["page"]["total"]==3 and len(projected["uncertainty"]["parameters"])==2
        assert issues["matching_findings"]>0
        row=overlap["observation_evidence"][0]
        assert [c["source_line"] for c in row["components"]]==[1209,1210]
        assert math.isclose(row["z_frozen"],(row["Iobs"]-row["Icalc"])*row["frozen_sqrt_weight"])
        manifest=json.loads((root/"article-fit"/"manifest.json").read_text())
        assert manifest["operation"]["role_counts"]=={"work":11492}
        assert manifest["operation"]["validation_engine"]=="rust"
    (root/"fit").rename(root/"renamed fit")
    with server(root) as call:
        def evidence(**kwargs):
            return call("evidence",path="renamed fit",**kwargs)
        d=evidence()["reports"][0]["data"]["decision"]
        assert all(Path(x["arguments"]["path"]).name=="renamed fit" for x in d["next"])
        assert len(evidence(topic="starts")["reports"][0]["data"]["starts"])==4
        hkl=",".join(str(x) for x in o["components"][0]["hkl"])
        assert evidence(topic="observations",reflection=hkl,group=1)["reports"][0]["data"]["observation_evidence"]==[o]
        evidence(topic="observations",group=11493,fail=True)
        evidence(topic="covariance",parameters="Unknown.z",fail=True)
        assert evidence(topic="alerts",level="B",limit=1)["reports"][0]["findings"][0]["level"]=="B"
        (home/"other.json").write_text('{}')
        p=root/"renamed fit"/"validation"/"report.json"
        p.rename(p.with_suffix(".saved"))
        p.symlink_to(home/"other.json")
        assert "outside" in str(evidence(topic="alerts",fail=True))
    print("Agent workflow passed: discovery, gates, multistart refinement, stored evidence, permissions")


with tempfile.TemporaryDirectory() as td:
    home=Path(td)
    root=home/"研究 project"
    root.mkdir()
    run(root,home)
