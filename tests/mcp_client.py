"""Exercise the installed MCP SDK against the real stdio binary."""
import asyncio
import json
from pathlib import Path
import shutil
import sys
import tempfile
import subprocess
from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client

exe = Path(sys.argv[1]).resolve()
examples = Path(__file__).resolve().parents[1] / "examples"

async def client(root, flags):
    server = StdioServerParameters(command=str(exe),args=["mcp","--root",str(root),*flags])
    async with stdio_client(server) as (reader, writer):
        async with ClientSession(reader,writer) as session:
            res = await session.initialize()
            assert res.server_info.name == "ariadne-do"
            tools = {t.name:t for t in (await session.list_tools()).tools}
            assert {"ariadne_check","ariadne_xprep","ariadne_result","ariadne_geometry","ariadne_read"} <= set(tools)
            assert ("ariadne_refine" in tools) == ("--allow-write" in flags)
            assert "ariadne_official" not in tools
            assert len((await session.list_resources()).resources) >= 3
            assert "ariadne_check" in (await session.read_resource("ariadne://guide")).contents[0].text
            assert {p.name for p in (await session.list_prompts()).prompts} >= {"crystal_review","refinement_review"}
            async def call(k,fail=False,**args):
                response = await session.call_tool("ariadne_"+k,args)
                assert response.is_error == fail, (k,response.content[0].text[:500])
                assert json.loads(response.content[0].text) == response.structured_content
                return response.structured_content
            files = await call("files")
            assert "岩盐 sample.cif" in [f["path"]for f in files["items"]]
            v = await call("check",path="岩盐 sample.cif",full=True)
            assert v["reports"][0]["metrics"]["sites_cell"] == 8
            assert v["reports"][0]["findings"] == []
            cached = json.loads((await session.read_resource("ariadne://results/"+v["result_id"])).contents[0].text)
            assert cached["result_id"]==v["result_id"]
            p = await call("result",result_id=v["result_id"],section="atoms",limit=1)
            assert p["page"]["total"]==2 and p["page"]["next"]==1
            p = await call("result",section="atoms",offset=1,limit=1)
            assert p["page"]["items"][0]["label"]=="Cl1"
            salt="岩盐 sample.cif"
            v=await call("coordination",path=salt,section="polyhedra")
            assert v["page"]["items"][0]["nearest_template"]=="octahedral"
            v=await call("stereo",path=salt,section="stereocentres")
            assert v["page"]["total"]==0
            v=await call("transform",path=salt,reindex="primitive",section="new_cell_contents")
            assert v["page"]["value"]=={"Na":1,"Cl":1}
            v=await call("powder",path=salt,step=0.025,two_theta=55.0)
            assert v["reports"][0]["sections"]["powder_pattern"]==2201
            pg=await call("result",section="powder_pattern",offset=2196,limit=50)
            assert pg["page"]["next"] is None and len(pg["page"]["items"])==5
            assert pg["page"]["items"][-1][0]==55
            stats=json.loads((await session.read_resource("ariadne://workspace")).contents[0].text)
            assert stats["table_bytes"]>0
            v = await call("check",text=(examples/"broken.cif").read_text(),level="A")
            assert all(f["level"]=="A" for f in v["reports"][0]["findings"])
            assert v["reports"][0]["file"].startswith("inline:")
            v = await call("catalog",code="PLAT232")
            assert v["reports"][0]["data"]["catalog"]["items"][0]["type"]=="2"
            saved="PLAT242_ALERT_2_C Low Ueq C2\nPLAT242_ALERT_2_C Low Ueq C6\n2 ALERT level C"
            v=await call("read",text=saved,section="findings",limit=1)
            assert v["page"]["total"]==2
            await call("read",text=saved.replace("2 ALERT","3 ALERT"),fail=True)
            await call("check",fail=True,path="missing.cif")
            await call("check",fail=True,path="../outside.cif")
            await call("check",fail=True,path="link.cif")
            await call("check",fail=True,path="-")
            await call("check",fail=True,path="岩盐 sample.cif",fakeflag=True)
            await call("check",fail=True,path="岩盐 sample.cif",deep="true")
            if "--allow-write" in flags:
                v=await call("report",text=saved,output="验证.html")
                assert (root/"验证.html").is_file() and v["written"]=={"output":"验证.html"}
                w=await call("transform",path=salt,reindex="primitive",fcf="demo.fcf",omit_absent=True,out_dir="原胞")
                assert w["written"]=={"out_dir":"原胞"} and (root/"原胞/data.hkl").is_file()
                await call("transform",path=salt,reindex="primitive",fcf="demo.fcf",out_dir="错误",fail=True)
                assert not (root/"错误").exists()
                await call("report",text=saved,output="验证.html",fail=True)
                await call("report",text=saved,output="../write.html",fail=True)
                await call("report",text=saved,output="away/escaped.html",fail=True)
                if "--allow-external" in flags:
                    v=await call("prepare",path="岩盐 sample.cif",fcf="demo.fcf",out_dir="精修 job",wavelength=.71073)
                    assert (root/"精修 job/model.cif").exists()
                    assert v["reports"][0]["info"]["target"]=="ariadnexl"
            else:
                await call("report",text=saved,output="no.html",fail=True)
                assert not (root/"no.html").exists()
            print("SDK",res.protocol_version,len(tools),"tools",flags,"passed")
async def main():
    with tempfile.TemporaryDirectory()as td:
        home=Path(td)
        for i,flags in enumerate([[],["--allow-write"],["--allow-write","--allow-external"]]):
            root=home/("project "+str(i));root.mkdir()
            shutil.copy(examples/"NaCl.cif",root/"岩盐 sample.cif")
            shutil.copy(examples/"synthetic.fcf",root/"demo.fcf")
            shutil.copy(examples/"NaCl.cif",home/"outside.cif")
            (root/"link.cif").symlink_to(home/"outside.cif")
            (root/"away").symlink_to(home,target_is_directory=True)
            await client(root,flags)
        lines=["{",json.dumps(dict(jsonrpc="2.0",method="ping",id=9))]
        p=subprocess.run([exe,"mcp","--root",home],input="\n".join(lines)+"\n",text=True,capture_output=True,check=True,timeout=10)
        assert [json.loads(s).get("error",{}).get("code")for s in p.stdout.splitlines()]==[-32700,None]
asyncio.run(main())
