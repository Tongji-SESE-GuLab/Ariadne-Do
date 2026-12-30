"""Synthetic three-batch experiment. The first and last sets never intersect."""
import io, json, subprocess, sys
from pathlib import Path
import numpy as np
exe=Path(sys.argv[1]).resolve()
rng=np.random.default_rng(27)
indices=[(h,k,l) for h in range(1,7) for k in range(1,4) for l in range(1,6)]
rng.shuffle(indices)
values=500*rng.random(len(indices))+100
params={1:(1.,0.),2:(.4,1.75),3:(3.2,-1.3)}
def make(data):
    return "h,k,l,I,sigma,batch\n"+"".join(",".join(map(str,row))+"\n" for row in data)
def run(data,*args,error=False):
    p=subprocess.run([exe,"xprep","-","--cell","10,11,12,90,90,90","--sg","1",*args],
                     input=make(data).encode(),capture_output=True)
    assert (p.returncode==2)==error,p.stdout[:650]
    if not error:return p.stdout
data=[];expected=[]
for batch,ids in [(3,range(46,90)),(1,range(0,46)),(2,range(32,60))]:
    k,db=params[batch]
    for index in ids:
        h=indices[index]
        s2=.25*np.linalg.norm(np.divide(h,[10.,11.,12.]))**2
        factor=k*np.exp(2*db*s2)
        data.append([*h,values[index]/factor,1/factor,batch])
        expected.append([*h,values[index],1,batch])
args=["--scale-batches","--scale-model","isotropic"]
r=json.loads(run(data,*args,"--json"))["reports"][0]
for batch in r["data"]["scales"]:
    np.testing.assert_allclose([batch["I_scale"],batch["delta_B_A2"]],params[batch["batch"]],rtol=1e-8,atol=1e-9)
result=np.loadtxt(io.BytesIO(run(data,*args,"--format","csv")),skiprows=1,delimiter=",")
np.testing.assert_allclose(result[:,:6],np.array(expected),rtol=1e-8)
run(data[:-28],*args,error=True)
# Gross outlier, normal negatives and an ambiguous pair. Replace no observation silently.
bad=[[1,2,3,10,1,1],[1,2,3,11,1,1],[1,2,3,9,1,1],[1,2,3,48,1,1],
     [2,3,4,-3,2,1],[2,3,4,30,2,1],[3,4,5,10,1,1]]
q=json.loads(run(bad,"--json","--reject-sigma","5"))["reports"][0]
assert q["metrics"]["rejected_observations"]==1 and q["metrics"]["negative_intensities"]==1
assert q["data"]["rejections"][0]["I"]==48
assert json.loads(run(bad,"--json"))["reports"][0]["metrics"]["observations"]==len(bad)
print("Indirect scale graph, resolution-dependent B factors, sigma propagation, disconnected batch and recorded rejection passed")
