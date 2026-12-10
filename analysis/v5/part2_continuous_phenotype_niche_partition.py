"""Realized continuous phenotype-associated climate breadth.
Two globally disjoint observer halves, fixed geographic pair standardization,
soft-anchor variance decomposition and conditional climate HDR. Aggregate only.
"""
import argparse,json
import numpy as np
import pandas as pd
from scipy.special import softmax
from scipy.spatial.distance import cdist
from analysis.v5 import part2_continuous_marked_sdm_hypervolume as P

B,A=P.B,P.A
OUT=P.ROOT/"part2_continuous_phenotype_niche_partition"
SEED=20261210
NPAIR=16384
BOOT=399
H=(.5,1.)
MIN_ESS=128.
ANCHORS=8
DOMAINS=P.DOMAINS
METRICS=("climate_distance_random","climate_distance_trait_weighted",
         "distance_reduction","distance_reduction_fraction",
         "climate_kernel_random","climate_kernel_trait_weighted","kernel_gain",
         "mean_trait_pair_kernel","min_pair_ess")

def prepare(f):
    x=f[P.CLIMATE].to_numpy(float);y=f[P.TRAITS].to_numpy(float)
    b=B.R.block(f);u=f.user_id.astype(str).to_numpy()
    h=B.E.obs_fold(u);c=A.cellid(f.latitude,f.longitude,1)
    rg=f.range_state.to_numpy()
    assert not set(u[h==0])&set(u[h==1])
    n=np.flatnonzero(rg=="native")
    w=P.blockweights(f.iloc[n],b[n])
    xm,xs=P.scale(x[n],w);ym,ys=P.scale(y[n],w)
    x=(x-xm)/xs;y=(y-ym)/ys
    return x,y,b,u,h,c,rg

def rosters(f,b,u,h,c,rg):
    by={};summary=[]
    for r in DOMAINS:
        v={}
        for k in np.unique(b[rg==r]):
            q=[np.flatnonzero((rg==r)&(b==k)&(h==j)) for j in (0,1)]
            if all(len(i)>=20 and len(np.unique(u[i]))>=8 and len(np.unique(c[i]))>=3 for i in q):
                v[int(k)]=[(i,P.rw(f.iloc[i])) for i in q]
        by[r]=v
        for j in (0,1):
            raw=(rg==r)&(h==j)
            keep=raw&np.isin(b,list(v))
            summary.append(dict(range=r,half=j,records=int(raw.sum()),supported_records=int(keep.sum()),
                observers=len(np.unique(u[raw])),supported_observers=len(np.unique(u[keep])),
                cells=len(np.unique(c[raw])),supported_cells=len(np.unique(c[keep])),
                blocks=len(np.unique(b[raw])),supported_blocks=len(v)))
    return by,summary

def pair_stats(x0,x1,y0,y1):
    ed=np.mean((x0-x1)**2,axis=1);td=np.sum((y0-y1)**2,axis=1)
    ke=np.exp(-5*ed/(2*P.H**2))
    out=[]
    for hh in H:
        kt=np.exp(-td/(2*hh**2));w=P.norm(kt)
        out.append([ed.mean(),w@ed,ke.mean(),w@ke,kt.mean(),P.ess(w)])
    return np.array(out)

def pair_table(x,y,roster):
    pairs=[];stats=[];candidate=0;failed=0
    for a in sorted(roster):
        for b in sorted(roster):
            candidate+=1
            i,wi=roster[a][0];j,wj=roster[b][1]
            vv=[]
            for rep in (0,1):
                rng=np.random.default_rng(np.random.SeedSequence([SEED,a,b,rep]))
                ia=i[rng.choice(len(i),NPAIR,replace=True,p=wi)]
                ib=j[rng.choice(len(j),NPAIR,replace=True,p=wj)]
                vv.append(pair_stats(x[ia],x[ib],y[ia],y[ib]))
            v=np.stack(vv)
            if np.min(v[:,:,5])<MIN_ESS:
                failed+=1;continue
            pairs.append((a,b));stats.append(v)
    assert len(pairs)+failed==candidate
    return np.array(pairs,int).reshape(-1,2),np.array(stats,float).reshape(-1,2,2,6)

def summarize(v,w):
    w=P.norm(w);z=np.einsum("p,phf->hf",w,v)
    d0,d1,k0,k1,kt,_=z.T
    d=d0-d1
    assert (d0>0).all()
    return np.column_stack([d0,d1,d,d/d0,k0,k1,k1-k0,kt,v[:,:,5].min(0)])

def pair_analysis(x,y,roster,bootweights):
    pair,vals=pair_table(x,y,roster)
    result=[];support=[]
    for scope in ("same_block","between_blocks","all_pairs"):
        avail=np.array([(a==b if scope=="same_block" else a!=b if scope=="between_blocks" else True) for a,b in pair],bool)
        p=pair[avail];v=vals[avail]
        n=len(p);ids=np.unique(p);nb=len(ids);same=int(np.sum(p[:,0]==p[:,1]))
        total=len(roster) if scope=="same_block" else len(roster)*(len(roster)-1) if scope=="between_blocks" else len(roster)**2
        support.append(dict(scope=scope,candidate_pairs=total,supported_pairs=n,excluded_pairs=total-n,
            supported_blocks=nb,off_diagonal_pairs=n-same,
            min_pair_ess=float(v[:,:,:,5].min()) if n else None))
        if n==0:continue
        vv=v.mean(1);estimate=summarize(vv,np.ones(n))
        rep=np.stack([summarize(v[:,j],np.ones(n)) for j in (0,1)])
        gate=nb>=8 and (scope=="same_block" or n-same>=8)
        draws=[]
        if gate:
            for m in bootweights:
                ww=m[p[:,0]]*np.where(p[:,0]==p[:,1],1.,m[p[:,1]])
                draws.append(summarize(vv,ww))
        if draws:
            lo,hi=np.quantile(np.stack(draws),[.025,.975],axis=0)
        else:lo=hi=np.full_like(estimate,np.nan)
        omit=[]
        for k in ids:
            q=(p[:,0]!=k)&(p[:,1]!=k)
            if q.any():omit.append(summarize(vv[q],np.ones(q.sum())))
        for i,hh in enumerate(H):
            for j,name in enumerate(METRICS):
                ov=[a[i,j] for a in omit]
                result.append(dict(scope=scope,trait_bandwidth=hh,metric=name,estimate=float(estimate[i,j]),
                    lo=float(lo[i,j]) if gate else None,hi=float(hi[i,j]) if gate else None,
                    mc_rep0=float(rep[0,i,j]),mc_rep1=float(rep[1,i,j]),
                    mc_absolute_difference=float(abs(rep[0,i,j]-rep[1,i,j])),
                    interval_status="conditional_block_multiplier" if gate else "descriptive_only",
                    blocks=nb,pairs=n,valid_bootstrap=len(draws),loo_valid=len(ov),loo_total=nb,
                    loo_min=float(min(ov)) if ov else None,loo_max=float(max(ov)) if ov else None))
    return result,support

def half_weight(roster,j):
    if not roster:return np.empty(0,int),np.empty(0)
    i=np.concatenate([roster[k][j][0] for k in sorted(roster)])
    w=np.concatenate([roster[k][j][1]/len(roster) for k in sorted(roster)])
    return i,P.norm(w)

def components(p,m,q):
    assert np.isclose(p.sum(),1) and (p>0).all()
    mu=m.sum(0);total=float(q.sum()-mu@mu)
    center=m/p[:,None]
    between=float(p@np.sum((center-mu)**2,axis=1))
    within=float(np.sum(q-p*np.sum(center*center,axis=1)))
    assert min(total,between,within)>=-1e-8
    np.testing.assert_allclose(total,between+within,rtol=1e-8,atol=1e-9)
    return dict(total_trace=total,within_trace=within,between_trace=between,
        between_fraction=between/total,within_fraction=within/total)

def decomposition(x,y,w,b,anchors):
    w=P.norm(w)
    pi=softmax(-cdist(y,anchors,"sqeuclidean")/(2*P.H**2),axis=1)
    # Avoid numerical underflow on extraordinarily extreme records, preserving
    # nonnegative normalized responsibilities. Such anchors can still fail ESS.
    pi=np.maximum(pi,1e-300);pi/=pi.sum(1)[:,None]
    np.testing.assert_allclose(pi.sum(1),1,atol=1e-10)
    p=w@pi;sq=np.sum(x*x,axis=1)
    m=pi.T@(w[:,None]*x);q=pi.T@(w*sq)
    mn=np.zeros_like(m);qn=np.zeros_like(q)
    for k in np.unique(b):
        a=b==k;mass=w[a].sum();pb=w[a]@pi[a]/mass
        mn+=pb[:,None]*(w[a]@x[a])[None,:]
        qn+=pb*(w[a]@sq[a])
    np.testing.assert_allclose(m.sum(0),mn.sum(0),atol=1e-9)
    np.testing.assert_allclose(q.sum(),qn.sum(),atol=1e-9)
    obs=components(p,m,q);null=components(p,mn,qn)
    np.testing.assert_allclose(obs["total_trace"],null["total_trace"],atol=1e-9)
    return pi,p,obs,null

def grouped_ess(w,g):
    _,i=np.unique(g,return_inverse=True)
    return P.ess(np.bincount(i,weights=P.norm(w)))

def geometry(x,y,b,u,rosters):
    if not rosters["native"]:return [],[],pd.DataFrame(),[]
    ni,nw=zip(*(half_weight(rosters["native"],j) for j in (0,1)))
    ni=np.concatenate(ni);nw=P.norm(np.concatenate(nw))
    rng=np.random.default_rng(SEED)
    perm=rng.permutation(len(ni));ni=ni[perm];nw=nw[perm]
    anchors=y[ni[P.systematic(nw,ANCHORS,rng)]]
    decom=[];support=[];rows=[];agg=[]
    for r in DOMAINS:
        if not rosters[r]:continue
        info=[]
        for j in (0,1):
            i,w=half_weight(rosters[r],j)
            pi,p,obs,null=decomposition(x[i],y[i],w,b[i],anchors)
            v=dict(range=r,half=j,records=len(i),blocks=len(rosters[r]),
                   between_fraction_excess=obs["between_fraction"]-null["between_fraction"])
            v.update({"observed_"+k:a for k,a in obs.items()});v.update({"block_null_"+k:a for k,a in null.items()})
            decom.append(v)
            a=[]
            for k in range(ANCHORS):
                ww=P.norm(w*pi[:,k])
                a.append(dict(w=ww,mass=float(p[k]),record_ess=P.ess(ww),observer_ess=grouped_ess(ww,u[i]),
                              block_ess=grouped_ess(ww,b[i])))
            info.append((i,w,a))
        eligible=[all(z[2][k]["record_ess"]>=100 and z[2][k]["observer_ess"]>=20 and z[2][k]["block_ess"]>=3 for z in info) for k in range(ANCHORS)]
        for j,(i,w,a) in enumerate(info):
            for k,d in enumerate(a):
                support.append(dict(range=r,half=j,anchor=k,eligible=bool(eligible[k]),**{q:v for q,v in d.items() if q!="w"}))
            for rep in (0,1):
                rng=np.random.default_rng(np.random.SeedSequence([SEED,DOMAINS.index(r),j,rep]))
                base=x[i[P.systematic(w,P.CENTERS,rng)]]
                for k,d in enumerate(a):
                    if not eligible[k]:continue
                    con=x[i[P.systematic(d["w"],P.CENTERS,rng)]]
                    v=P.compare_hdr(base,con,rng)
                    rows.append(dict(range=r,half=j,rep=rep,anchor=k,anchor_mass=d["mass"],
                        conditional_volume_ratio=v["comparison_volume"]/v["reference_volume"],**v))
    h=pd.DataFrame(rows)
    if len(h):
        keys=["range","half","anchor"]
        for col in ("reference_volume","comparison_volume","intersection_volume","jaccard","density_overlap","conditional_volume_ratio"):
            q=h.groupby(keys)[col];h[col+"_rep_relative_difference"]=(q.transform("max")-q.transform("min"))/np.maximum(q.transform("mean"),1e-12)
        h["mc_status"]=np.where((h.reference_volume_ess>=100)&(h.comparison_volume_ess>=100)&(h.union_ess>=100)&
          (h.reference_volume_rep_relative_difference<=.2)&(h.comparison_volume_rep_relative_difference<=.2)&
          (h.jaccard_rep_relative_difference<=.2)&(h.density_overlap_rep_relative_difference<=.2)&
          (abs(h.reference_hdr_mass-.95)<=.03)&(abs(h.comparison_hdr_mass-.95)<=.03),"pilot_mc_stable","mc_unstable")
        for (r,j,rep),g in h.groupby(["range","half","rep"]):
            w=P.norm(g.anchor_mass.to_numpy())
            v=dict(range=r,half=int(j),rep=int(rep),supported_anchors=len(g),supported_anchor_mass=float(g.anchor_mass.sum()),
                   stable_anchors=int(g.mc_status.eq("pilot_mc_stable").sum()))
            for name in ("conditional_volume_ratio","jaccard","density_overlap","comparison_mass_outside_reference","reference_mass_outside_comparison"):
                v[name]=float(w@g[name].to_numpy())
            agg.append(v)
    return decom,support,h,agg

def evaluate(f):
    x,y,b,u,h,c,rg=prepare(f)
    roster,s=rosters(f,b,u,h,c,rg)
    rng=np.random.default_rng(SEED);ids=np.unique(b);bw=np.ones((BOOT,int(b.max())+1));bw[:,ids]=rng.exponential(size=(BOOT,len(ids)))
    effects=[];pairs=[]
    for r in DOMAINS:
        a,q=pair_analysis(x,y,roster[r],bw)
        effects.extend(dict(range=r,**v) for v in a);pairs.extend(dict(range=r,**v) for v in q)
    d,a,g,ag=geometry(x,y,b,u,roster)
    return dict(effects=pd.DataFrame(effects),record_support=pd.DataFrame(s),pair_support=pd.DataFrame(pairs),
        decomposition=pd.DataFrame(d),anchor_support=pd.DataFrame(a),hypervolume=pd.DataFrame(g),geometry_summary=pd.DataFrame(ag))

def self_test():
    rng=np.random.default_rng(11)
    # Exact product of climate and phenotype pair distributions (independence).
    e=rng.normal(size=(40,5));t=rng.normal(size=(35,3))
    e0=np.repeat(e,35,axis=0);t0=np.tile(t,(40,1))
    v=pair_stats(e0,np.zeros_like(e0),t0,np.zeros_like(t0))
    np.testing.assert_allclose(v[:,0],v[:,1],atol=1e-12)
    np.testing.assert_allclose(v[:,2],v[:,3],atol=1e-12)
    # Strong realized environmental assortment known by construction.
    e=rng.normal(size=(6000,5));t=e[:,:3]
    v=pair_stats(e,np.zeros_like(e),t,np.zeros_like(t))
    assert (v[:,0]>v[:,1]).all() and (v[:,3]>v[:,2]).all()
    # Standardizing each geographic pair preserves zero within-pair contrast,
    # even when pairs have very different phenotype proximity and climates.
    a=np.array([[[.2,.2,.7,.7,.95,100],[.2,.2,.7,.7,.99,100]],
                [[2.,2.,.1,.1,.05,100],[2.,2.,.1,.1,.2,100]]])
    z=summarize(a,np.ones(2));np.testing.assert_allclose(z[:,[2,3,6]],0,atol=1e-12)
    # Exact soft-anchor identity; climate variation and trait vary only by block
    # so conditional-on-block independent construction gives same moments.
    n=100;b=np.repeat(np.arange(4),n);x=rng.normal(size=(len(b),5))+b[:,None]
    y=np.repeat(rng.normal(size=(4,3)),n,axis=0);anchors=y[::n]
    pi,p,o,null=decomposition(x,y,np.ones(len(b)),b,anchors)
    np.testing.assert_allclose(o["between_fraction"],null["between_fraction"],atol=1e-12)
    x=rng.normal(size=(1000,5));y=x[:,:3];b=np.arange(len(x))%10
    _,_,o,null=decomposition(x,y,np.ones(len(x)),b,y[:8])
    assert o["between_fraction"]>null["between_fraction"]
    p,v=pair_table(x,y,{})
    assert p.shape==(0,2) and v.shape==(0,2,2,6)
    print("Exact independent pair, known signal, geographic weighting, variance decomposition and support checks passed",flush=True)

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--self-test",action="store_true");ap.add_argument("--species",choices=["arvense","vulgare"])
    args=ap.parse_args()
    if args.self_test:self_test();return
    if not args.species:ap.error("--species required")
    sp="Cirsium "+args.species;_,f,_=P.load(sp)
    ans=evaluate(f);OUT.mkdir(parents=True,exist_ok=True)
    for name,d in ans.items():
        d.insert(0,"species",sp);d.to_csv(OUT/(name+".csv"),index=False)
    summary=dict(species=sp,source_marks=len(f),rows={k:len(v) for k,v in ans.items()},
        scope="observed continuous phenotype-associated climate dispersion, not individual specialization or causal effect")
    (OUT/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary),flush=True)
if __name__=="__main__":main()
