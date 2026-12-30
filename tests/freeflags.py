"""Round-trip held-out families with independent MTZ and CSV readers."""
import csv, io, json, tempfile, subprocess, sys
from pathlib import Path
import gemmi
import numpy as np
exe=Path(sys.argv[1]).resolve()
case=Path(__file__).resolve().parents[1]/"examples"/"hklf4"
def run(*args,failed=False):
    p=subprocess.run([exe,"xprep",*args],capture_output=True)
    assert p.returncode==(2 if failed else 0),(args,p.stdout[:400],p.stderr[:600])
    return p.stdout
with tempfile.TemporaryDirectory() as tmp:
    base=Path(tmp)
    d=base/"dataset"
    fn=base/"f.mtz"
    args=[case/"data.hkl","--meta",case/"experiment.json","--holdout",".10","--seed","1729"]
    run(*args,"--out-dir",d,"-o",fn,"--merge")
    mtz=gemmi.read_mtz_file(str(fn))
    flags=np.asarray(mtz.column_with_label("FreeR_flag"))
    assert (flags==0).sum()==101 and (flags==1).sum()==911
    assert len((d/"data.hkl").read_text().splitlines())==912
    vals=json.loads((d/"reflections.json").read_text())["free_flags"]
    assert len(vals)==1012 and sum(vals)==101
    counts=json.loads(run(fn,"--json"))["reports"][0]["data"]["partition"]["counts"]
    assert counts=={"audit":101,"work":911}
    csvpath=base/"full.csv"
    run(fn,"-o",csvpath)
    rows=list(csv.DictReader(io.StringIO(csvpath.read_text())))
    assert [r["role"]=="audit" for r in rows]==list(flags==0)
    back=json.loads(run(csvpath,"--meta",case/"experiment.json","--format","ariadnexl"))
    assert back["free_flags"]==list(flags==0)
    run(fn,"--format","hkl",failed=True)
    assert len(run(fn,"--format","hkl","--work-only").splitlines())==912
    flags[:]=1-flags
    inv=base/"alternate.mtz";mtz.write_to_file(str(inv))
    run(inv,"--format","csv",failed=True)
    assert run(inv,"--free-value","1","--format","csv")==csvpath.read_bytes()
    print("Protected MTZ, CSV, AriadneXL and HKL working export",counts)
