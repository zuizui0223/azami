"""Bounds on geography-conditioned climatic breadth using already completed aggregates.
No phenotype classes in the estimand, no new access to private observations.
"""
import argparse,hashlib,json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd

B_SHA="73d9c9b1bf14fc9b680a849d3caa2f531ef8a1a82649720564958d5c7091ffb3"
G_SHA="d689d5ded5aa47eabf4cd5c30b51a7cb3de3394b58b73fe528037a9c378c9066"
TOL=1e-8
def read(path,sha,name):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==sha
    with ZipFile(path) as z:
        assert z.testzip() is None
        r=json.loads(z.read("receipt.json"))
        assert r["status"]=="COMPLETE"
        return pd.read_csv(z.open(name)),r

def bound(v,bt,br):
    # E[Var(E|T,R)] lies between zero and min(W_T,W_R).
    # Between-region component at fixed continuous phenotype:
    # G_T = Var(E[E|T,R])-Var(E[E|T]).
    assert min(v,bt,br)>=-TOL and max(bt,br)<=v+TOL
    w=v-bt
    lo=max(0.,br-bt);hi=w
    return lo,hi,0.,min(w,v-br)

def selftest():
    # Four independent equally probable trait and geography combinations.
    # E=2*T+3*R, total=3.25, between T=1, between R=2.25.
    b=bound(3.25,1.,2.25)
    np.testing.assert_allclose(b,[1.25,2.25,0,1.])
    # Actual geography conditional increment 2.25 belongs to the interval.
    assert b[0]<=2.25<=b[1]
    # Weak marginal trait information cannot rule out a strong interaction.
    # E=T xor R (balanced binary), each marginal mean constant.
    b=bound(.25,0,0)
    assert b[0]==0 and b[1]==.25
    print("PASS nested variance bounds and interaction counterexample",flush=True)

def main(bfile,gfile,out):
    b,rb=read(bfile,B_SHA,"variance.csv")
    g,rg=read(gfile,G_SHA,"metrics.csv")
    assert len(b)==1568 and len(g)==448
    q=b.loc[b.scope.eq("all")&b.weight.eq("record")&b.domain.eq("annual3")&b.axis.eq("trace")].copy()
    assert len(q)==28 and not q.duplicated(["species","range_state","subset"]).any()
    np.testing.assert_allclose(q.total,q.within+q.between,rtol=0,atol=TOL)
    # PR252's geography_first_region is the centroid trace conditional on
    # geography alone, despite repeated output by hard subset. Under RAW
    # f=1, linear deposition plus symmetric padded Gaussian smoothing
    # preserves each per-record climate mean, and its kernel trace is
    # separated. Thus this term is on the exact PR218 raw PC3 scale.
    g=g.loc[g.comparison.eq("introduced_vs_native")&g.scale.eq("all")&
            g.weight.eq("record")&g.adjustment.eq("raw")].copy()
    assert len(g)==56
    rows=[];proof=[]
    for (sp,geo),h in g.groupby(["species","geography"],sort=True):
        assert len(h)==14
        arm={}
        for name,pre in [("native","reference"),("introduced","target")]:
            zz=q.loc[q.species.eq(sp)&q.range_state.eq(name)].set_index("subset")
            assert len(zz)==7
            cols=[pre+"_climate_breadth",pre+"_kernel",pre+"_geography_first_region"]
            a=h[cols].to_numpy(float)
            np.testing.assert_allclose(a,np.broadcast_to(a[0],a.shape),rtol=0,atol=TOL)
            latent,kernel,br=a[0]
            v=latent-kernel
            np.testing.assert_allclose(zz["total"],v,rtol=0,atol=TOL)
            proof.append(dict(species=sp,geography=geo,range_state=name,raw_total=float(v),
              smoothed_total=float(latent),kernel=float(kernel),geography_centroid_trace=float(br),
              max_total_replay_error=float(abs(zz["total"]-v).max())))
            arm[name]=(zz,br)
        for subset in arm["native"][0].index:
            r=dict(species=sp,geography=geo,subset=subset)
            for name,(zz,br) in arm.items():
                z=zz.loc[subset]
                lo,hi,wl,wh=bound(z["total"],z["between"],br)
                r.update({name+"_total":float(z["total"]),name+"_within_trait":float(z["within"]),
                    name+"_between_trait":float(z["between"]),name+"_between_region_unconditional":float(br),
                    name+"_conditional_geography_lower":lo,name+"_conditional_geography_upper":hi,
                    name+"_within_region_trait_lower":wl,name+"_within_region_trait_upper":wh,
                    name+"_conditional_geography_share_lower":lo/z["within"],
                    name+"_conditional_geography_share_upper":hi/z["within"]})
            r["delta_conditional_geography_lower"]=r["introduced_conditional_geography_lower"]-r["native_conditional_geography_upper"]
            r["delta_conditional_geography_upper"]=r["introduced_conditional_geography_upper"]-r["native_conditional_geography_lower"]
            r["delta_within_trait_region_lower"]=r["introduced_within_region_trait_lower"]-r["native_within_region_trait_upper"]
            r["delta_within_trait_region_upper"]=r["introduced_within_region_trait_upper"]-r["native_within_region_trait_lower"]
            r["delta_within_trait_total"]=r["introduced_within_trait"]-r["native_within_trait"]
            assert r["delta_conditional_geography_lower"]<=r["delta_conditional_geography_upper"]+TOL
            rows.append(r)
    assert len(rows)==28 and len(proof)==8
    out.mkdir(parents=True,exist_ok=False)
    pd.DataFrame(rows).to_csv(out/"bounds.csv",index=False)
    pd.DataFrame(proof).to_csv(out/"raw_scale_replay.csv",index=False)
    rec=dict(status="COMPLETE",source_observations=161089,rows=len(rows),raw_only=True,record_only=True,
      continuous_trait_conditioning=True,common_trait_reweighted=False,source_access=False,
      not_sampling_intervals=True,no_new_fit=True,source_SHA256={"continuous_B":B_SHA,"geography":G_SHA})
    (out/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    print("CONTINUOUS_BOUND_RECEIPT",json.dumps(rec),flush=True)
    for r in proof:print("RAW_SCALE",json.dumps(r,allow_nan=False),flush=True)
    for r in rows:print("CONTINUOUS_BOUND",json.dumps(r,allow_nan=False),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    p.add_argument("--b",type=Path);p.add_argument("--g",type=Path);p.add_argument("--out",type=Path)
    a=p.parse_args()
    if a.self_test:selftest()
    else:main(a.b,a.g,a.out)
