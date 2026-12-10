"""Exact four-mixture decomposition on the existing JTNM v0.2 joints.
No fitted model, ancestry assignment, or new source/scale selection.
"""
import hashlib
import json
import sys
from zipfile import ZipFile
import numpy as np
import pandas as pd
from analysis.v5 import jtnm_availability_niche as V

A,C,G,D=V.A,V.C,V.G,V.D
TOL=V.TOL
OUT=A.ROOT/"part2_niche_composition_kernel"
BASE=A.ROOT/"private/jtnm_v02_reference.zip"
SHA="68e15395cb0ffff9250c7409d34f4aac1e9e96cd13968e4be3dcb17ff6421266"
LABELS=("NN","IN","NI","II")
# First letter = phenotype weights; second = conditional climate kernel.
def signed_split(values):
    nn,inn,ni,ii=values
    comp=.5*((inn-nn)+(ii-ni))
    cond=.5*((ni-nn)+(ii-inn))
    return comp,cond

def decomposition(q,within,coords,t0,t1):
    for p in q:
        assert p.min()>=-TOL
        np.testing.assert_allclose(p.sum(),1.,atol=TOL,rtol=0)
    breadth=np.array([V.moments(p,coords)[1] for p in q])
    within=np.asarray(within,float)
    between=breadth-within
    assert np.min(between)>=-TOL
    result={}
    for name,values in (("breadth",breadth),("within",within),("between",between)):
        c,k=signed_split(values)
        total=values[3]-values[0]
        np.testing.assert_allclose(c+k,total,atol=TOL,rtol=TOL)
        for a,v in zip(LABELS,values):result[name+"_"+a]=float(v)
        result[name+"_delta"]=float(total)
        result[name+"_composition"]=float(c)
        result[name+"_conditional"]=float(k)
        result[name+"_composition_native_kernel"]=float(values[1]-values[0])
        result[name+"_composition_target_kernel"]=float(values[3]-values[2])
        result[name+"_conditional_native_weights"]=float(values[2]-values[0])
        result[name+"_conditional_target_weights"]=float(values[3]-values[1])
    for term in ("delta","composition","conditional"):
        np.testing.assert_allclose(result["breadth_"+term],result["within_"+term]+result["between_"+term],atol=TOL,rtol=TOL)
    c,k=signed_split(q)
    delta=q[3]-q[0]
    err=float(np.abs(c+k-delta).sum())
    assert err<TOL
    comp=float(.5*np.abs(c).sum());cond=float(.5*np.abs(k).sum())
    dt=V.tv(t0,t1);de=V.tv(q[0],q[3])
    assert comp<=dt+TOL and de<=comp+cond+TOL
    result.update(density_composition_TV=comp,density_conditional_TV=cond,
        density_total_TV=de,density_triangle_cancellation=comp+cond-de,
        density_reconstruction_L1_error=err,
        composition_native_kernel_TV=V.tv(q[1],q[0]),
        composition_target_kernel_TV=V.tv(q[3],q[2]),
        conditional_native_weights_TV=V.tv(q[2],q[0]),
        conditional_target_weights_TV=V.tv(q[3],q[1]))
    assert max(result["composition_native_kernel_TV"],result["composition_target_kernel_TV"])<=dt+TOL
    assert (t0>0).all() and (t1>0).all()
    r=t1/t0;s=t0/t1
    result.update(max_target_over_reference_trait_weight=float(r.max()),
        max_reference_over_target_trait_weight=float(s.max()),
        target_weight_in_ratio_gt20=float(t1[r>20].sum()),
        reference_weight_in_ratio_gt20=float(t0[s>20].sum()))
    return result

def extend_context(c):
    a,b=c["arms"]
    c["swapped"]=[np.zeros_like(a["p"]),np.zeros_like(b["p"])]
    c["swapped_within"]=[0.,0.]
    return c

def consume(c,i,j0,j1):
    # The original code is used without alteration for all v0.2 estimands.
    V.consume(c,i,j0,j1)
    a,b=c["arms"]
    for k,(arm,j,other) in enumerate(((a,j0,b),(b,j1,a))):
        t=arm["t"][i];v=other["t"][i]
        kernel=j*arm["f"]/arm["z"]/t
        np.testing.assert_allclose(kernel.sum(),1.,atol=TOL,rtol=0)
        c["swapped"][k]+=v*kernel
        c["swapped_within"][k]+=v*V.moments(kernel,c["coords"])[1]

def finish(c):
    row=V.finish(c)
    a,b=c["arms"]
    q=(a["p"],c["swapped"][0],c["swapped"][1],b["p"])
    w=(a["within"],c["swapped_within"][0],c["swapped_within"][1],b["within"])
    row.update(decomposition(q,w,c["coords"],a["t"],b["t"]))
    np.testing.assert_allclose([row["breadth_NN"],row["breadth_II"],row["density_total_TV"]],
        [row["reference_climate_breadth"],row["target_climate_breadth"],row["climate_TV"]],atol=TOL,rtol=TOL)
    return row

def compute(L0,L1,y0,y1,B0,B1,h):
    coords=[np.arange(lo,hi)*G.STEP for lo,hi in zip(L0.lo,L0.hi)]
    np.testing.assert_array_equal(L0.lo,L1.lo);np.testing.assert_array_equal(L0.hi,L1.hi)
    p0,p1=V.soft(y0,h),V.soft(y1,h)
    _,_,f0,f1=D.analog(B0,B1)
    raw=extend_context(V.context(L0,L1,p0,p1,y0,y1,np.ones(L0.shape),np.ones(L1.shape),coords,"raw"))
    adj=extend_context(V.context(L0,L1,p0,p1,y0,y1,f0,f1,coords,"common_availability"))
    for i in range(p0.shape[1]):
        j0,j1=L0.smooth(p0[:,i]),L1.smooth(p1[:,i])
        for c in (raw,adj):consume(c,i,j0,j1)
    out=[finish(c) for c in (raw,adj)]
    np.testing.assert_allclose(out[0]["climate_TV"],D.tv(L0.p,L1.p),atol=TOL,rtol=0)
    return out

def discrete(p0,p1,k0,k1):
    p0=np.asarray(p0,float);p1=np.asarray(p1,float)
    k0=np.asarray(k0,float);k1=np.asarray(k1,float)
    coords=[np.arange(k0.shape[1],dtype=float)]
    v0=np.array([V.moments(k,coords)[1] for k in k0])
    v1=np.array([V.moments(k,coords)[1] for k in k1])
    return decomposition((p0@k0,p1@k0,p0@k1,p1@k1),
        (p0@v0,p1@v0,p0@v1,p1@v1),coords,p0,p1)

def self_test():
    V.self_test()
    p=np.array([.8,.2]);r=np.array([.3,.7])
    a=np.array([[.9,.1,0.],[0.,.2,.8]])
    b=np.array([[.1,.2,.7],[.6,.3,.1]])
    comp=discrete(p,r,a,a)
    cond=discrete(p,p,a,b)
    mix=discrete(p,r,a,b)
    same=discrete(p,p,a,a)
    for x,k in ((comp,"conditional"),(cond,"composition")):
        for name in ("breadth","within","between","density"):
            col=name+"_"+k+("_TV" if name=="density" else "")
            np.testing.assert_allclose(x[col],0.,atol=TOL)
    assert abs(mix["breadth_composition_native_kernel"]-mix["breadth_composition_target_kernel"])>1e-5
    np.testing.assert_allclose([same["breadth_delta"],same["density_total_TV"],same["within_delta"]],0.,atol=TOL)
    rng=np.random.default_rng(42)
    e=rng.normal(size=(160,3));y=rng.normal(size=(160,3));w=np.ones(len(y))/len(y)
    L=V.Lattice(e,w)
    rows=compute(L,L,y,y,L.p,L.p,.6)
    for q in rows:
        np.testing.assert_allclose([q["breadth_composition"],q["breadth_conditional"],q["density_composition_TV"],q["density_conditional_TV"]],0.,atol=TOL)
    print("PASS composition-only/conditional-only/mixed/identical and exact original-lattice replay",flush=True)

def main():
    assert hashlib.sha256(BASE.read_bytes()).hexdigest()==SHA
    with ZipFile(BASE) as z:
        assert z.testzip() is None
        old=pd.read_csv(z.open("metrics.csv"),dtype={"region":str,"continent":str})
    # Run the original authenticated source/availability workflow with a
    # strictly additive compute function; do not modify the source module.
    V.OUT=OUT
    V.compute=compute
    V.main()
    key=V.KEY+["bandwidth","adjustment"]
    d=pd.read_csv(OUT/"metrics.csv",dtype={"region":str,"continent":str})
    assert len(old)==len(d)==64 and not old.duplicated(key).any() and not d.duplicated(key).any()
    j=d.merge(old,on=key,how="outer",validate="one_to_one",indicator=True,suffixes=("","_old"))
    assert j._merge.eq("both").all()
    errors={}
    for k in old:
        if k in key:continue
        if pd.api.types.is_numeric_dtype(old[k]):
            errors[k]=float(np.max(np.abs(j[k]-j[k+"_old"])))
        else:
            assert j[k].eq(j[k+"_old"]).all()
    assert max(errors.values())<TOL,"V02_REPLAY_MISMATCH"
    r=json.loads((OUT/"receipt.json").read_text())
    r.update(v02_replay_SHA256=SHA,v02_replay_rows=len(j),v02_max_replay_error=max(errors.values()),
        v02_replay_errors=errors,four_mixture_decomposition=True,
        signed_arithmetic_not_causal=True)
    (OUT/"receipt.json").write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print(d[(d.comparison=="introduced_vs_native")&(d.adjustment=="common_availability")][
        ["species","background","weight","bandwidth","breadth_delta","breadth_composition","breadth_conditional",
         "within_composition","within_conditional","density_composition_TV","density_conditional_TV"]].to_string(index=False),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
