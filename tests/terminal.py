"""Verify key handling, report edits, resize, calculations and raw-mode recovery."""
from pathlib import Path
import tempfile
import time
import sys
import json
import pexpect
import pyte
import termios

x = Path(sys.argv[1]).resolve()
root = Path(__file__).resolve().parents[1]
with tempfile.TemporaryDirectory() as wd:
    wd = Path(wd)
    report = wd / "sample.chk"
    report.write_text("Data block: I\nPLAT232_ALERT_2_B Ag1 -- N3\n"
                      "PLAT242_ALERT_2_C Low Ueq C2\nPLAT242_ALERT_2_C Low Ueq C6\n"
                      "1 ALERT level B\n2 ALERT level C\n")
    proc = pexpect.spawn(str(x), ["tui", str(report),str(root /"examples/NaCl.cif")],
                         cwd=str(wd), encoding="utf-8", dimensions=(30,112),timeout=20)
    screen = pyte.Screen(112,30)
    stream = pyte.Stream(screen)
    raw = []
    def expect(*need,timeout=20,absent=()):
        end=time.monotonic()+timeout
        while time.monotonic()<end:
            try:
                chunk=proc.read_nonblocking(16384,timeout=.05)
                raw.append(chunk)
                stream.feed(chunk)
            except pexpect.TIMEOUT:
                pass
            content="\n".join(screen.display)
            if all(s in content for s in need) and all(s not in content for s in absent):
                return
        raise AssertionError((need,content))
    try:
        expect("Ariadne Do","PLAT232_ALERT_2_B","[1/2]")
        assert not termios.tcgetattr(proc.child_fd)[3] & termios.ICANON
        proc.send("u")
        expect("刚性键位移差","PLAT232")
        proc.send("\r")
        expect("PLAT232_ALERT_2_B","Ag1 -- N3")
        proc.send("\x1b")
        expect("PLAT242_ALERT_2_C")
        proc.send("c")
        expect("Alerts · C","1/2","Low Ueq C2")
        proc.send("/C6\r")
        expect("1/1","Low Ueq C6")
        proc.send("wMeasured. 已核实\r")
        expect("Response edited","Measured.","已核实")
        proc.send("e回复 01.json\r")
        expect("Saved","回复 01.json")
        obj=json.loads((wd/"回复 01.json").read_text())
        assert obj["reports"][0]["findings"][2]["author_response"]=="Measured. 已核实"
        proc.send("]")
        expect("[2/2]","NaCl.cif")
        proc.send("3")
        expect("Geometry","coordination")
        proc.send("f"+str(root/"examples/synthetic.fcf")+"\r")
        expect("Recalculated")
        proc.send("[r")
        expect("[1/2]","Recalculated","sample.chk")
        proc.send("e原报告.json\r")
        expect("Saved","原报告.json")
        t=json.loads((wd/"原报告.json").read_text())["reports"][0]
        assert "fcf_rows" not in t["metrics"] and t["findings"][2]["author_response"].endswith("已核实")
        proc.send("]")
        expect("[2/2]","NaCl.cif")
        proc.send(":measure --atoms Na1,Cl1@1_455\r")
        expect("Completed","measure","[3/3]")
        proc.send(":reflections\r")
        expect("Completed","reflections","[4/4]")
        proc.send("e衍射结果.json\r")
        expect("Saved","衍射结果.json")
        result=json.loads((wd/"衍射结果.json").read_text())["reports"][0]
        assert result["metrics"]["fcf_rows"]==4
        proc.send("[[")
        expect("[2/4]")
        proc.send("?")
        expect("Quick keys","Switch between views")
        proc.send("?")
        expect("Ready",absent=("Quick keys",))
        proc.send(':view -o "三维 结构.html"\r')
        expect("Completed","draw","[5/5]")
        scene=wd/"三维 结构.html"
        assert 'Na1' in scene.read_text() and 'Cl1' in scene.read_text()
        before=scene.stat().st_mtime_ns
        proc.send('r')
        expect("Recalculated")
        assert scene.stat().st_mtime_ns==before
        proc.send(':official --submit\r')
        expect("use a native analysis")
        proc.send("5")
        expect("Reflections")
        screen.resize(lines=15,columns=58)
        proc.setwinsize(15,58)
        expect("q quit","Reflections")
        proc.send("1")
        expect("Summary","q quit")
        proc.send("o")
        expect("Files","sample.chk")
        proc.send("q")
        proc.expect(pexpect.EOF)
        assert "\x1b[?1049l" in proc.before
        assert termios.tcgetattr(proc.child_fd)[3] & termios.ICANON
        proc.close()
        assert proc.exitstatus==0
        print("PTY passed · filters, response, export, datasets, analysis, help, resize, files, restore")
    finally:
        if proc.isalive():
            proc.terminate(force=True)

    # Reuse the job after restarting the terminal. A view or refresh must
    # never launch a second optimizer or change an archived result.
    import subprocess
    sample=root/"examples"/"hklf5"
    job=wd/"双晶 fit"
    subprocess.run([x,"refine",sample/"model.cif","--hkl",sample/"overlap.hkl","--hklf","5",
                    "--same-phase","--domain-fractions","0.58962,0.41038","--strategy","multistart",
                    "--out-dir",job,"--joint-backend","cpu-mixed","--json"],
                   stdout=subprocess.DEVNULL,check=True,timeout=90)
    before=(job/"result.json").stat().st_mtime_ns
    proc=pexpect.spawn(str(x),["tui",str(job)],cwd=str(wd),encoding="utf-8",dimensions=(34,126),timeout=20)
    screen=pyte.Screen(126,34)
    stream=pyte.Stream(screen)
    try:
        expect("Domain 1","0.589578","GooF_sigma","B 69","Jacobian rank")
        proc.send("2")
        expect("PLAT","Alerts")
        proc.send("v")
        expect("observation_evidence","Group 774","256.285")
        proc.send(":evidence --topic observations --group 1\r")
        expect("Group 1 ","3128.05","input_row")
        proc.send("s")
        expect("input","profile","cyclic","final_fractions")
        proc.send("d")
        expect("diagnostics","chi_squared","11492")
        proc.send(":evidence --topic summary\r")
        expect("Domain 2","0.410421")
        proc.send("r")
        expect("Recalculated","Domain 1")
        assert (job/"result.json").stat().st_mtime_ns==before
        proc.send("q")
        proc.expect(pexpect.EOF)
        proc.close()
        assert proc.exitstatus==0
        print("PTY passed · saved fit, review, residuals, starts, diagnostics, re-open")
    finally:
        if proc.isalive():
            proc.terminate(force=True)
