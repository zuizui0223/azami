"""Exact decomposition of the existing V18 R1 joint density correspondence."""
import argparse,json
from pathlib import Path
from itertools import permutations
import numpy as np
import pandas as pd
from scipy.stats import t as student_t
from analysis.v5 import part1_v18_r1_count_audit as D

LABELS=("angle","chroma","outline")
SUBSETS={m:tuple(k for k in range(3) if m&(1<<k)) for m in range(1,8)}
ORDERS=list(permutations(range(3)))
REF=np.array([.1490516391,.05179155566,.1432583419,.05276054024])

def marg(a,S):
    axes=tuple(k for k in range(3) if k not in S)
    return dict(lo=a["lo"][list(S)],hi=a["hi"][list(S)],
                p=a["p"].sum(axis=axes,dtype=np.float64) if axes else a["p"])

def overlap(a,b):
    lo=np.maximum(a["lo"],b["lo"]);hi=np.minimum(a["hi"],b["hi"])
    if np.any(hi<=lo):return 0.
    sa=tuple(slice(int(i),int(j)) for i,j in zip(lo-a["lo"],hi-a["lo"]))
    sb=tuple(slice(int(i),int(j)) for i,j in zip(lo-b["lo"],hi-b["lo"]))
    return min(1.,float(np.minimum(a["p"][sa],b["p"][sb]).sum(dtype=np.float64)))

def allocate(v):
    assert v.shape[-1]==8
    phi=np.zeros(v.shape[:-1]+(3,))
    for order in ORDERS:
        mask=0
        for k in order:
            nxt=mask|(1<<k)
            inc=v[...,nxt]-v[...,mask]
            assert np.min(inc)>=-2e-7, "marginal TV monotonicity"
            phi[...,k]+=inc/6
            mask=nxt
    np.testing.assert_allclose(phi.sum(axis=-1),v[...,7],atol=1e-12)
    return phi

def projection(x,v,phi,A):
    # Fixed nuisance projection (intercept alone, or V18 count terms).
    Y=np.column_stack([x,1-v[:,7],phi,1-v[:,[1,2,4]]])
    R=Y-A@np.linalg.lstsq(A,Y,rcond=None)[0]
    den=np.sqrt(np.sum(R[:,0]**2)*np.sum(R[:,1]**2))
    assert den>0
    joint=float(R[:,0]@R[:,1]/den)
    comp=-(R[:,0]@R[:,2:5])/den
    np.testing.assert_allclose(comp.sum(),joint,atol=1e-11)
    marginal=np.array([D.corr(R[:,0],R[:,i]) for i in (5,6,7)])
    return np.r_[joint,comp,marginal]

def selftest():
    D.selftest()
    rng=np.random.default_rng(162)
    p=rng.random((4,5,6));p/=p.sum()
    q=p.copy()
    a=dict(lo=np.zeros(3,dtype=int),hi=np.array(p.shape),p=p)
    b=dict(lo=np.zeros(3,dtype=int),hi=np.array(q.shape),p=q)
    v=np.array([[0]+[1-overlap(marg(a,S),marg(b,S)) for S in SUBSETS.values()]])
    np.testing.assert_allclose(allocate(v),0,atol=1e-12)
    # Same marginals, distinct dependence: interaction gets shared by two domains.
    p=np.zeros((2,2,1));q=p.copy();p[0,0,0]=p[1,1,0]=.5
    q[0,1,0]=q[1,0,0]=.5
    a=dict(lo=np.zeros(3,dtype=int),hi=np.array(p.shape),p=p)
    b=dict(lo=np.zeros(3,dtype=int),hi=np.array(q.shape),p=q)
    v=np.array([[0]+[1-overlap(marg(a,S),marg(b,S)) for S in SUBSETS.values()]])
    np.testing.assert_allclose(allocate(v),[[.5,.5,0]],atol=1e-12)
    x=rng.normal(size=40);p=rng.random((40,3))/3
    v=np.column_stack([p@np.array([(m>>k)&1 for k in range(3)]) for m in range(8)])
    projection(x,v,allocate(v),np.column_stack([np.ones(40),rng.normal(size=40)]))
    print("PASS marginalization, TV monotonicity, Shapley additivity, shared dependence and correlation identity",flush=True)

def main():
    ap=argparse.ArgumentParser()
    for k in ("source","receipt","out"):ap.add_argument("--"+k,type=Path)
    ap.add_argument("--self-test",action="store_true")
    a=ap.parse_args();selftest()
    if a.self_test:return
    d,prov=D.B.load_source(a.source,a.receipt,D.B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    taxa,mean,sd=D.B.prepare(d,"photo_equal")
    z=[(t["z"]-mean)/sd for t in taxa];n=np.array([len(v) for v in z])
    keys=list(d.groupby("accepted_key",sort=True).groups)
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False)
    tab=pd.read_csv(D.S.MAP);assert len(tab)==174 and tab.species.is_unique
    labs=D.resolve(raw,keys,dict(zip(tab.species,tab.scheme+":"+tab.section)))
    groups=np.array([("section:"+s) if s!="unmapped" else ("taxon:"+str(i)) for i,s in enumerate(labs)])
    assert len(np.unique(groups))==152
    i,j=np.triu_indices(242,1);assert len(i)==29161
    clim=[v[:,:5] for v in z]
    g1=D.climate_gram(clim,D.SEEDS[0]);g2=D.climate_gram(clim,D.SEEDS[1])
    C1,_,_=D.normalized(g1);C2,_,_=D.normalized(g2);C,_,_=D.normalized((g1+g2)/2)
    qa=D.validate_climate(clim,C);qa["bank_mean_abs"]=float(np.mean(abs(C1[i,j]-C2[i,j])))
    assert qa["rmse"]<=.03 and qa["bank_mean_abs"]<=.03
    X=C[i,j]
    hdr=[D.hdr(t[:,5:],.25) for t in z]
    V=np.zeros((len(i),8));J=np.empty(len(i))
    ms={m:[marg(t,S) for t in hdr] for m,S in SUBSETS.items()}
    for k,(u,w) in enumerate(zip(i,j)):
        J[k],q,*_=D.trait_pair(hdr[u],hdr[w])
        for m in range(1,7):V[k,m]=1-overlap(ms[m][u],ms[m][w])
        V[k,7]=1-q
    lo=np.log(np.minimum(n[i],n[j]));hi=np.log(np.maximum(n[i],n[j]))
    lo=(lo-lo.mean())/lo.std();hi=(hi-hi.mean())/hi.std()
    A=np.column_stack([np.ones(len(i)),lo,hi,lo**2,hi**2,lo*hi])
    E=np.column_stack([X,J,1-V[:,7]]);R=E-A@np.linalg.lstsq(A,E,rcond=None)[0]
    vals=[D.corr(X,J),D.corr(R[:,0],R[:,1]),D.corr(X,1-V[:,7]),D.corr(R[:,0],R[:,2])]
    np.testing.assert_allclose(vals,REF,atol=1e-8,rtol=0)
    print("PASS all four original V18 correlations",vals,flush=True)
    phi=allocate(V)
    rows=[]
    for name,P in (("raw",A[:,:1]),("count_adjusted",A)):
        point=projection(X,V,phi,P)
        reps=[]
        for g in np.unique(groups):
            k=(groups[i]!=g)&(groups[j]!=g)
            reps.append(projection(X[k],V[k],phi[k],P[k]))
        b=np.stack(reps);se=np.sqrt((len(b)-1)/len(b)*((b-b.mean(axis=0))**2).sum(axis=0))
        t=student_t.ppf(.975,len(b)-1)
        for k,label in enumerate(["joint"]+["contribution_"+s for s in LABELS]+["marginal_"+s for s in LABELS]):
            rows.append(dict(adjustment=name,component=label,estimate=point[k],se=se[k],
                             lo=point[k]-t*se[k],hi=point[k]+t*se[k],blocks=len(b),pairs=len(i)))
    a.out.mkdir(parents=True,exist_ok=False)
    tables={"decomposition":pd.DataFrame(rows),"mean_tv":pd.DataFrame([
        dict(subset="+".join(LABELS[k] for k in S),mean_tv=V[:,m].mean()) for m,S in SUBSETS.items()]),
        "mean_allocation":pd.DataFrame([dict(domain=s,mean_tv_allocation=phi[:,k].mean()) for k,s in enumerate(LABELS)])}
    for k,f in tables.items():
        f.to_csv(a.out/(k+".csv"),index=False);print(k.upper()+"_BEGIN\n"+f.to_csv(index=False,float_format="%.10g")+k.upper()+"_END",flush=True)
    receipt=dict(status="R1_R2_MODULE_BRIDGE_COMPLETE",source=prov,records=len(d),taxa=len(z),pairs=len(i),
                 replay=vals,numerical=qa,blocks=152,step=.25,h=.5,additivity_error=float(np.max(abs(phi.sum(1)-V[:,7]))),
                 limitations="Descriptive allocation of joint distribution association; not independent module effects, evolutionary convergence, selection or calibrated causal inference. No private rows.")
    (a.out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("RECEIPT",json.dumps(receipt),flush=True)
if __name__=="__main__":main()
