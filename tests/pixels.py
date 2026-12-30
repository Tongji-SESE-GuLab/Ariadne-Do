"""Compare compressed pixel likelihoods with direct fits, on controlled simulated regions."""
import itertools
import json
from pathlib import Path
import subprocess,sys,tempfile
import numpy as np
from scipy.special import gammaln, logsumexp
from scipy.optimize import minimize, brentq
from scipy.stats import chi2
from ariadne import reduction_native as reference
from ariadne_xtal.model import Structure
from ariadne_xtal.scattering import calculated_intensities

exe=Path(sys.argv[1]).resolve()
rng=np.random.default_rng(31661)
def write(path,value):
    path.write_text(json.dumps(value,allow_nan=False))
def invoke(*args,invalid=False):
    p=subprocess.run([exe,*args,"--json","--fail-on","none"],capture_output=True,timeout=90)
    if invalid:
        assert p.returncode==2,(args,p.stdout[:450]);return
    assert p.returncode==0,(args,p.stderr[:600],p.stdout[:720])
    return json.loads(p.stdout)["reports"][0]["data"]

def columns(x,centres):
    p=np.exp(-.5*((x[:,None]-np.asarray(centres))/.85)**2)
    return p/p.sum(axis=0)
def gaussian(root):
    region=root/"region.json"
    worst=0.
    for index,n in enumerate([99,215,1001,41,21,2,4]):
        x=np.linspace(-5,5,n)
        B=np.column_stack([x**i for i in range(2)])
        p=columns(x,[-.7,.5,1.8])
        if index==1:p[:,1]=p[:,0]
        if index==2:
            p[:,0]*=1e-6
            B=np.column_stack([B,3*B[:,0]])
        if index==3:p[:,1]=np.ones(n)/n
        if index in (4,5):p[:,:]=np.ones((n,3))/n
        if index==6:B=np.zeros((n,0))
        offset=np.linspace(1,4,n)
        v=(1+np.sin(x)**2)*1.4
        mask=np.ones(n,dtype=bool)
        if n>10:mask[3::11]=False
        y=offset+p@np.array([41.,-19.,9.])+np.sqrt(v)*rng.normal(size=n)+B@np.arange(5,5+B.shape[1])
        q=dict(data=y.tolist(),profiles=p.tolist(),background=B.tolist(),valid=mask.tolist(),chunk_rows=23,
               offset=offset.tolist(),variance=v.tolist(),noise={"kind":"gaussian","source":"controlled simulation","variance_fixed":True},
               component_hkl=[[1,0,0],[1,1,1],[2,3,1]],domain_ids=[0,1,0],interval_contrasts=[[1.,1.,0.]])
        if n>10:
            q["data"][3]=None;q["variance"][3]=0.;q["profiles"][3][0]=None
        write(region,q)
        save=root/f"fit-{index}"
        d=invoke("integrate",region,"--out-dir",save)["region"]
        assert d==json.loads((save/"result.json").read_text())
        assert d["structure_group"]==json.loads((save/"structure_groups.json").read_text())["groups"][0]
        obs=d["observation"];diagnostic=d["diagnostic_fit"]
        expected=reference.compress_gaussian(y-offset,p,variance=v,background=B,valid=mask)
        assert obs["rank"]==expected.rank and obs["background_rank"]==expected.background_rank,(index,obs)
        expected_fit=expected.fit()
        assert diagnostic["individual_identifiable"]==expected_fit["individual_identifiable"],diagnostic
        if index==2:
            for chunk in (8,16,20,21,64,87,1500):
                write(region,dict(q,chunk_rows=chunk))
                alternate=invoke("integrate",region)["region"]["observation"]
                np.testing.assert_allclose(alternate["residual_constant"],expected.residual_constant,rtol=1e-11)
        if index==1:
            assert diagnostic["intensities"][:2]==[None,None] and diagnostic["contrasts"][0]["estimable"]
        if index==0:assert diagnostic["intensities"][1]<0
        if expected.rank==3:
            np.testing.assert_allclose(diagnostic["covariance"],expected_fit["covariance"],rtol=2e-9,atol=1e-7)
            if B.shape[1]==obs["background_rank"]:
                np.testing.assert_allclose(diagnostic["joint_covariance_intensity_then_background"],expected_fit["joint_covariance_intensity_then_background"],rtol=3e-8,atol=2e-10)
        R=np.asarray(obs["R"]).reshape((-1,3));z=np.asarray(obs["z"])
        for h in rng.normal(0,30,size=(5,3)):
            target=(y-offset-p@h)[mask]/np.sqrt(v[mask])
            b=B[mask]/np.sqrt(v[mask,None])
            resid=target-b@np.linalg.lstsq(b,target,rcond=None)[0]
            raw_cost=resid@resid
            projected=np.sum((R@h-z)**2)+obs["residual_constant"]
            worst=max(worst,abs(projected-raw_cost))
            np.testing.assert_allclose(projected,raw_cost,rtol=1e-11,atol=2e-11)
    print("Gaussian",index+1,"regions",35,"direct comparisons, max delta chi2",worst)
    q["noise"].pop("variance_fixed")
    write(region,q)
    invoke("integrate",region,invalid=True)

def counts(root):
    x=np.linspace(-4,4,45)
    p=columns(x,[-.65,.83])
    B=np.ones((len(x),1))
    matrix=np.column_stack([p,B])
    for i,means in enumerate(([111.,57.,3.4],[0.,150.,6.],[75.,14.,1.35],[0.,0.,0.])):
        mu=matrix@means
        y=rng.poisson(mu)
        if i==1:y=np.round(mu)
        q=dict(data=y.tolist(),profiles=p.tolist(),background=B.tolist(),noise=dict(kind="poisson",source="simulated counts",
               poisson_counts_verified=True,gain=1.,readout_variance=0.),interval_contrasts=[[1.,0.],[1.,1.]],confidence_level=.95)
        noisy=i==2
        if noisy:
            y=y*2.37+rng.normal(0,1.3,len(x))
            q.update(data=y.tolist(),noise=dict(kind="poisson_gaussian",source="controlled ADU simulation",gain=2.37,readout_variance=1.69))
        req=root/"integrate.json";file=root/"pixel.json"
        write(req,dict(action="integrate",problem=file.name));write(file,q)
        result=invoke("run",req,"--out-dir",root/f"counts-{i}")["region"]
        fit=result["fit"];intervals=result["intervals"]
        assert fit["converged"] and all(p["status"]=="ok" for p in intervals),(fit,intervals)
        assert "structure_group" not in result
        values=np.array(fit["intensities"]+fit["background_coefficients"])
        if not noisy:
            expected=reference.fit_poisson(y,p,background=B)
            ref=expected.to_dict()
            np.testing.assert_allclose(fit["poisson_deviance"],ref["poisson_deviance"],rtol=2e-8,atol=3e-8)
            np.testing.assert_allclose(values[:2],ref["intensities"],rtol=2e-5,atol=1e-4)
            for r in intervals:
                t=expected.profile_interval(r["contrast"])
                if t.get("lower") is not None:
                    np.testing.assert_allclose([r["lower"],r["upper"]],[t["lower"],t["upper"]],rtol=2e-6,atol=3e-6)
            if i==3:assert np.all(values==0.) and abs(intervals[0]["upper"]-.5*chi2.ppf(.95,1))<1e-8
        else:
            photons=np.arange(120)
            def nll(theta):
                m=np.maximum(matrix@theta,1e-200)
                terms=photons*np.log(m[:,None])-m[:,None]-gammaln(photons+1)-.5*((y[:,None]-2.37*photons)/1.3)**2-np.log(np.sqrt(2*np.pi)*1.3)
                return -np.sum(logsumexp(terms,axis=1))
            optimum=minimize(nll,means,bounds=[(0,None)]*3,method="Nelder-Mead",options={"xatol":1e-9,"fatol":1e-10})
            np.testing.assert_allclose(nll(values),optimum.fun,rtol=1e-10)
            np.testing.assert_allclose(fit["negative_log_likelihood"],optimum.fun,rtol=1e-10)
            for side in ["lower","upper"]:
                point=intervals[0][side]
                opt=minimize(lambda v:nll([point,*v]),values[1:],method="Nelder-Mead",bounds=[(0,None)]*2,
                          options={"xatol":1e-8,"fatol":1e-10})
                if point>0:np.testing.assert_allclose(2*(opt.fun-optimum.fun),chi2.ppf(.95,1),rtol=2e-6)
        print(q["noise"]["kind"],"intensities",fit["intensities"],"95% profile I1",[intervals[0]["lower"],intervals[0]["upper"]],"KKT",fit["kkt_error"])
    q["data"][12]=-.2
    write(file,q);invoke("integrate",file,invalid=True)

def chain(root):
    atoms=[dict(element=el,label=el+str(i+1),frac=xyz,u_iso=.03,refine_u=False,refine_xyz=False,
                f_prime=-.3,f_double_prime=1.7)for i,(el,xyz)in enumerate([("Ni",[.11,.25,.42]),("C",[.21,.32,.55]),("Cl",[.42,.55,.64])])]
    structure=dict(schema_version=1,atoms=atoms,cell=dict(a=9.,b=10.,c=10.,alpha=90.,beta=90.,gamma=90.),spacegroup="P 1",wavelength=.71073)
    h=np.asarray(list(itertools.product(range(1,5),range(-2,3),range(-3,4))),int)
    rng.shuffle(h)
    intensity=calculated_intensities(Structure.from_dict(structure),h,scale=2.6)
    x=np.linspace(-4,4,31)
    regions=[]
    expected=np.array([.637,.363])
    for i in range(50):
        profiles=columns(x,[0.,0.] if i%3==0 else [-.45,.55])
        sl=slice(2*i,2*i+2)
        b=np.column_stack([np.ones_like(x),x])
        y=profiles@(intensity[sl]*expected)+b@np.asarray([8.,.64])
        regions.append(dict(data=y.tolist(),profiles=profiles.tolist(),background=b.tolist(),variance=2.,
                noise=dict(kind="gaussian",source="synthetic calibration",variance_fixed=True),label=f"region-{i}",
                role="work" if i<40 else "audit",component_hkl=h[sl].tolist(),domain_ids=[0,1]))
    write(root/"structure.json",structure)
    write(root/"pixels.json",dict(regions=regions))
    report=invoke("integrate",root/"pixels.json","--out-dir",root/"spot")
    assert report["integration"]["rank_deficient_regions"]==17
    args=[root/"structure.json","--observations",root/"spot"/"structure_groups.json","--same-phase","--refine-fractions"]
    pre=invoke("inspect",*args)
    assert pre["decision"]["status"]=="ready"
    fit=invoke("refine",*args,"--strategy","multistart","--out-dir",root/"structure-fit")["decision"]
    assert fit["converged"] and fit["rank"]==2 and fit["role_counts"]["audit"]==10
    np.testing.assert_allclose(fit["domain_fractions"],expected,rtol=1e-8)
    assert fit["objective"]<1e-18
    print("pixel to structure",fit["role_counts"],"fractions",fit["domain_fractions"],"objective",fit["objective"])
    if len(sys.argv)>2:
        sample=Path(sys.argv[2])
        sample.mkdir(parents=True,exist_ok=True)
        write(sample/"structure.json",structure)
        write(sample/"pixels.json",dict(regions=regions))

with tempfile.TemporaryDirectory() as td:
    root=Path(td)
    gaussian(root)
    counts(root)
    chain(root)
