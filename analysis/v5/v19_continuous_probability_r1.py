"""V19 probability R1: continuous local trait density overlap, no geographic
or phenotype bins. Exact same observed anchors/draw support as grid-free R1.
Overlap of smoothed photographic distributions, not a probability of fitness,
species occurrence or an independent biological match. No new p-values.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import logsumexp, expit
from scipy.stats import norm
from analysis.v5 import v19_grid_free_wendland_r1 as G

S,R,B,D,F,J=G.S,G.R,G.B,G.D,G.F,G.J
H=.5 # fixed original continuous Part II KDE bandwidth, in native SD units
NQ=32
SCOPES=G.SCOPES
TERMS=("climate_distance","geographic_distance","analogue_overlap_gain","analogue_superiority")
SEED=20261209

def logpdf(q,z):
    # Equal-weight Gaussian mixture; constants cancel in density ratios.
    # q: pair x proposal x dim; z: pair x component x dim.
    ds=np.maximum(0.,(q*q).sum(-1)[:,:,None]+(z*z).sum(-1)[:,None,:]
                   -2*np.einsum("nqd,nkd->nqk",q,z,optimize=False))
    return logsumexp(-ds/(2*H*H),axis=-1)-np.log(z.shape[1])

def proposal(z,ix,noise):
    q=z[np.arange(len(z))[:,None],ix]+H*noise
    return q,logpdf(q,z)

def pair_overlap(z,q,own,i,j):
    """Stratified mixture importance estimate of integral min(p,q).
    E_p[min/(p+q)] + E_q[min/(p+q)]; bounded and symmetric.
    Two equal proposal halves diagnose integration precision only.
    """
    a=expit(-np.abs(own[i]-logpdf(q[i],z[j])))
    b=expit(-np.abs(own[j]-logpdf(q[j],z[i])))
    v=(a+b)
    full=v.mean(1)
    halfdiff=np.abs(v[:,:NQ//2].mean(1)-v[:,NQ//2:].mean(1))
    return full,halfdiff

def matched(x,y):
    """Same fixed geographic matching and ties as historical grid-free R1.
    P(overlap analogue > overlap control) + .5 P(tie), averaged over tied
    controls then analogues. This is a comparison probability, not a p-value.
    """
    near=np.flatnonzero(x[:,0]<=D.ANALOGUE_RMS)
    far=np.flatnonzero(x[:,0]>D.ANALOGUE_RMS)
    if not len(near) or not len(far):return None
    gap=np.abs(x[near,1,None]-x[far,1])
    best=gap.min(1)
    use=best<=D.GEO_TOL
    if not use.any():return None
    tied=np.isclose(gap[use],best[use,None],rtol=0,atol=1e-12)
    dif=y[near[use],None]-y[far]
    w=tied/tied.sum(1,keepdims=True)
    equal=np.isclose(dif,0.,atol=1e-12,rtol=0)
    sup=np.sum(w*(np.where(equal,.5,(dif>0).astype(float))),axis=1)
    return np.array([np.sum(w*dif,axis=1).mean(),sup.mean()]),int(use.sum())

def group_stats(obs,res,meta,a,b,within,oi,ri):
    uv=np.triu_indices(R.RARE,1) if within else np.indices((R.RARE,R.RARE)).reshape(2,-1)
    n=len(uv[0]);i=(a[:,None]*R.RARE+uv[0]).ravel();j=(b[:,None]*R.RARE+uv[1]).ravel()
    km=D.great_circle(meta["geo"][i],meta["geo"][j])
    valid,same=G.pair_masks(km,meta["h"][i],meta["h"][j],meta["fold"][i],meta["fold"][j],within)
    x=np.column_stack((np.linalg.norm(meta["x"][i]-meta["x"][j],axis=1)/np.sqrt(5),
                       np.log1p(km/100))).reshape(len(a),n,2)
    def eval_pairs(z,prop,mask):
        y=np.full(len(i),np.nan);half=np.full(len(i),np.nan)
        ix=np.flatnonzero(mask)
        # Bound working arrays; no row-level output.
        for start in range(0,len(ix),512):
            k=ix[start:start+512]
            y[k],half[k]=pair_overlap(z,*prop,i[k],j[k])
        return y.reshape(len(a),n),half.reshape(len(a),n)
    yo,ho=eval_pairs(obs,oi,valid);yr,hr=eval_pairs(res,ri,same)
    out=[]
    for y,h,mask in ((yo,ho,valid),(yo,ho,same),(yr,hr,same)):
        mask=mask.reshape(len(a),n);count=mask.sum(1)
        xx=np.zeros((len(a),2,2));xy=np.zeros((len(a),2));ac=np.zeros((len(a),2))
        nmatch=np.zeros(len(a),int);summary=np.zeros((len(a),2))
        for k in np.flatnonzero(count>=G.MIN_PAIRS):
            u=x[k,mask[k]];v=y[k,mask[k]]
            uc=u-u.mean(0);vc=v-v.mean()
            xx[k]=uc.T@uc/len(u);xy[k]=uc.T@vc/len(u)
            summary[k]=[v.mean(),h[k,mask[k]].mean()]
            m=matched(u,v)
            if m is not None:ac[k],nmatch[k]=m
        out.append((xx,xy,ac,nmatch,count,summary))
    return out

def summarize(s,a,b,W,within,scope):
    keep=s["nr"]>=R.DRAWS//2
    ok=s["na"]>=R.DRAWS//2
    # Identical supported groups and node weights to grid-free distance R1.
    nr=s["nr"][keep]
    aa,bb=a[keep],b[keep]
    weights=(W[:,aa] if within else W[:,aa]*W[:,bb]).astype(float)
    out=np.full((len(W),6),np.nan)
    if keep.any():
        q=np.einsum("bg,gij->bij",weights,s["xx"][keep]/nr[:,None,None])
        r=weights@(s["xy"][keep]/nr[:,None])
        ev=np.linalg.eigvalsh(q)
        valid=(ev[:,0]>1e-10)&(ev[:,1]<1e8*ev[:,0])&((weights>0).sum(1)>=3)
        if D.support(a,b,keep) and valid.any():
            out[valid,:2]=np.linalg.solve(q[valid],r[valid,:,None])[:,:,0]
        den=weights.sum(1)
        v=den>0
        out[v,4:]=weights[v]@(s["summary"][keep]/nr[:,None])/den[v,None]
    if D.support(a,b,keep&ok):
        w=weights[:,ok[keep]]
        z=s["ac"][keep&ok]/s["na"][keep&ok,None]
        den=w.sum(1)
        use=(den>0)&((w>0).sum(1)>=3)
        out[use,2:4]=(w[use]@z)/den[use,None]
    rows=[]
    for k,term in enumerate(TERMS+("mean_pair_overlap","mean_abs_mc_half_difference")):
        support=keep&(ok if k in (2,3) else True)
        v=out[1:,k];v=v[np.isfinite(v)]
        lo,hi=np.quantile(v,[.025,.975]) if len(v)>=.9*R.BOOT and np.isfinite(out[0,k]) else (np.nan,np.nan)
        rows.append(dict(scope=scope,level="within_taxon" if within else "cross_sector_taxon_pair",
            term=term,estimate=out[0,k],lo=lo,hi=hi,bootstrap_valid=len(v),
            groups=int(support.sum()),taxa=int(np.unique(np.r_[a[support],b[support]]).size),
            eligible_pair_draws=int(s["pairs"][support].sum()),
            matched_pair_draws=int(s["matches"][support].sum()) if k in (2,3) else 0))
    return rows

def analyze(taxa):
    sector=np.array([t["sector"] for t in taxa])
    W=D.taxon_weights(sector,R.BOOT,np.random.default_rng(SEED))
    rng=np.random.default_rng(SEED+101) # exact G.draw sequence
    mc=np.random.default_rng(SEED+202) # separate integration randomness
    specs=[]
    for within in (True,False):
        a,b=D.groups_for(sector,within);n=len(a)
        ss=[dict(xx=np.zeros((n,2,2)),xy=np.zeros((n,2)),ac=np.zeros((n,2)),
                 nr=np.zeros(n,int),na=np.zeros(n,int),matches=np.zeros(n,int),
                 pairs=np.zeros(n,int),summary=np.zeros((n,2))) for _ in SCOPES]
        specs.append((within,a,b,ss))
    for draw in range(R.DRAWS):
        obs,res,meta=G.draw(taxa,rng)
        obs,res=obs["z"],res["z"]
        ix=mc.integers(0,R.CAP,size=(len(obs),NQ))
        noise=mc.normal(size=(len(obs),NQ,3))
        oi=proposal(obs,ix,noise);ri=proposal(res,ix,noise)
        for within,a,b,ss in specs:
            for start in range(0,len(a),24):
                sl=slice(start,min(start+24,len(a)))
                for s,(q,r,ac,n,count,summary) in zip(ss,group_stats(obs,res,meta,a[sl],b[sl],within,oi,ri)):
                    ok=count>=G.MIN_PAIRS
                    s["xx"][sl]+=q;s["xy"][sl]+=r;s["ac"][sl]+=ac
                    s["nr"][sl]+=ok;s["na"][sl]+=n>0;s["matches"][sl]+=n
                    s["pairs"][sl]+=np.where(ok,count,0);s["summary"][sl]+=summary
        if (draw+1)%4==0:print("probability draws",draw+1,flush=True)
    return [r for within,a,b,ss in specs for scope,s in zip(SCOPES,ss)
            for r in summarize(s,a,b,W,within,scope)]

def self_test():
    rng=np.random.default_rng(32)
    # Equal-variance single-component Gaussian overlap has closed form.
    shifts=np.array([0.,.5,1.,2.]);n=5000
    z=np.zeros((2*n*len(shifts),1,3))
    z[1::2,0,0]=np.repeat(shifts,n)
    q,own=proposal(z,np.zeros((len(z),NQ),int),rng.normal(size=(len(z),NQ,3)))
    i=np.arange(0,len(z),2);j=i+1
    a,_=pair_overlap(z,q,own,i,j);b,_=pair_overlap(z,q,own,j,i)
    np.testing.assert_allclose(a,b,atol=1e-12)
    np.testing.assert_allclose(a.reshape(-1,n).mean(1),2*norm.cdf(-shifts/(2*H)),atol=.008)
    assert np.all((a>=0)&(a<=1+1e-12))
    x=np.array([[.1,1.],[1.,1.],[1.,1.],[.2,2.],[1.,2.]])
    v=np.array([.8,.2,.8,.3,.7])
    m,n=matched(x,v)
    ref,k=D.analogue_contrast(x,v[:,None])
    np.testing.assert_allclose(m[0],ref[0]);assert n==k==2
    np.testing.assert_allclose(m[1],.375)
    # Pair mask and support shape test on identical observed/residual fields.
    taxa=[]
    for t in range(2):
        anchors=[]
        y=rng.normal(size=(24,3))
        for k in range(R.RARE):
            anchors.append(dict(ix=np.arange(24),w=np.full(24,1/24),h=10.,geo=np.array([0.,k*3.+t*.1]),
                    x=np.full(5,k*.2),med=np.zeros(3),rmed=np.zeros(3),fold=0))
        taxa.append(dict(anchors=anchors,y=y,residual=y,sector=t))
    obs,res,meta=G.draw(taxa,rng);obs,res=obs["z"],res["z"]
    ix=rng.integers(0,R.CAP,size=(len(obs),NQ));noise=rng.normal(size=(len(obs),NQ,3))
    q=group_stats(obs,res,meta,np.array([0]),np.array([1]),False,proposal(obs,ix,noise),proposal(res,ix,noise))
    for k in range(1,3):
        for a,b in zip(q[0],q[k]):np.testing.assert_allclose(a,b)
    print("PASS Gaussian analytic overlap, symmetry, bounds, historical matching, probability of superiority and same-support checks",flush=True)

def main():
    ap=argparse.ArgumentParser()
    for k in ("source","receipt","out","baseline"):ap.add_argument("--"+k,type=Path,required=True)
    a=ap.parse_args()
    d,_=B.load_source(a.source,a.receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    _,center,sd=B.prepare(d,"photo_equal")
    x=(d[list(B.CLIMATE+B.EXTRA)].to_numpy(float)-center[:5])/sd[:5]
    yr=d[list(B.PHENOTYPE)].to_numpy(float);y=(yr-center[5:])/sd[5:]
    g,keys=pd.factorize(d.accepted_key,sort=True)
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False)
    table=pd.read_csv(S.MAP);assert len(table)==174 and table.species.is_unique
    sections=S.resolve(raw,list(keys),dict(zip(table.species,table.scheme+":"+table.section)))
    geo=d[["latitude","longitude"]].to_numpy(float)
    residual,fold,cert,mse=G.space_residual(d,x,yr,center,sd,g,sections,geo)
    taxa,cov=G.prepare(d,x,y,residual,fold,g)
    ref=pd.read_csv(a.baseline/"coverage.csv").iloc[0]
    for k in ("eligible_taxa","eligible_anchors","eligible_unique_records","same_fold_anchors"):
        assert cov[k]==ref[k],("COVERAGE_REPLAY_FAILED",k)
    rows=analyze(taxa);r=pd.DataFrame(rows)
    old=pd.read_csv(a.baseline/"grid_free_distances.csv")
    old=old.loc[old.metric=="energy_joint",["scope","level","term","groups","taxa","eligible_pair_draws","matched_pair_draws"]]
    match=r[r.term.isin(TERMS[:3])].copy()
    match["term"]=match.term.replace({"analogue_overlap_gain":"analogue_minus_control"})
    keys=["scope","level","term"]
    chk=match.merge(old,on=keys,suffixes=("_new","_old"),validate="one_to_one")
    assert len(chk)==len(old)==18
    for k in ("groups","taxa","eligible_pair_draws","matched_pair_draws"):
        np.testing.assert_array_equal(chk[k+"_new"],chk[k+"_old"])
    a.out.mkdir(parents=True,exist_ok=True)
    r.to_csv(a.out/"probability_overlap.csv",index=False)
    pd.DataFrame([cov]).to_csv(a.out/"coverage.csv",index=False)
    pd.DataFrame(cert).to_csv(a.out/"m0_fit_certificates.csv",index=False)
    print("PASS exact grid-free coverage and all 18 comparison supports",flush=True)
    print(r.to_string(index=False),flush=True)
    receipt=dict(status="COMPLETE",candidate_taxa=242,records=len(d),kernel_bandwidth=H,
        proposal_draws_per_distribution=NQ,local_mixture_components=R.CAP,draws=R.DRAWS,
        original_grid_free_run=48243175879,support_replay="18/18 exact",
        overlap="stratified mixture importance integral min(p,q), conditional on sampled empirical KDE",
        superiority="matched empirical comparison probability, ties half; not a p-value",
        smoothing="Gaussian KDE in common standardized photographic traits; not probability of exact value",
        uncertainty="conditional taxon-node bootstrap, not refit/spatial null",
        space="observed and climate-free residual same-fold support; not climate-causal",
        no_new_significance_test=True,aggregate_only=True)
    (a.out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
if __name__=="__main__":
    import sys
    if "--self-test" in sys.argv:self_test()
    else:main()
