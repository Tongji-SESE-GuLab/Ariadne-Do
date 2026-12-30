"""Time the final HKLF5 group prediction pass on a fitted fixed model.
Run with the AriadneXL interpreter. The single-domain scattering calculation,
scale, coefficients and the grouping of reflections are held constant.
"""
from pathlib import Path
import argparse
import json
import time
import statistics
import numpy as np
from ariadne_xtal import Structure, __version__
from ariadne_xtal.scattering import calculated_intensities


def benchmark(job, runs=3):
    obs=json.loads((job/"observations.json").read_text())
    fit=json.loads((job/"result.json").read_text())
    model=Structure.from_dict(fit["structure"])
    indices=[np.asarray(g["hkl"],int) for g in obs]
    hkl=np.concatenate(indices)
    bounds=np.cumsum([0]+[len(i) for i in indices])
    scale=fit["scale"]
    fraction=np.array(fit["domain_fractions"])
    multiplier = np.concatenate([fraction[g["domain_ids"]]*np.asarray(g.get("coefficients",1.)) for g in obs])
    reference = np.concatenate([np.array(g["predicted_components"]) for g in fit["groups"]])
    assert len(reference)==len(hkl)
    def time_it(batch):
        begin=time.perf_counter_ns()
        if batch:
            v=calculated_intensities(model,hkl,scale=scale)
            result=[v[i:j].copy() for i,j in zip(bounds[:-1],bounds[1:])]
        else:
            result=[calculated_intensities(model,h,scale=scale) for h in indices]
        components=multiplier*np.concatenate(result)
        t=(time.perf_counter_ns()-begin)*1e-6
        diff=abs(components-reference)
        np.testing.assert_allclose(components,reference,rtol=1e-10,atol=1e-8)
        print("batch" if batch else "group",t,"ms, max |dI|",max(diff),flush=True)
        return t,components
    # Small warmup to import libraries without timing.
    calculated_intensities(model,hkl[:64],scale=scale)
    timings=[[],[]]
    largest=0.
    for j in range(runs):
        pair=[]
        for k in [j%2,1-j%2]:
            ms,result=time_it(k)
            pair.append(result)
            timings[k].append(ms)
        largest=max(largest,float(np.max(abs(pair[1]-pair[0]))))
    med=list(map(statistics.median,timings))
    return dict(engine=__version__,kernel="Joint predictions at fixed fitted parameters, per-group vs batched",
                groups=len(obs),contributions=len(hkl),max_intensity_difference=largest,
                reference="AriadneXL direct final component predictions, unchanged model and group weights",
                before_ms=timings[0],after_ms=timings[1],median_ms=med,speedup=med[0]/med[1])

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("job",type=Path)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--runs",type=int,default=3)
    a=p.parse_args()
    a.out.write_text(json.dumps(benchmark(a.job,a.runs),indent=2)+"\n")

