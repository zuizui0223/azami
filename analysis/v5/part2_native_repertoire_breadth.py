"""Equal-observer native geographic repertoire breadth transfer.
Source restoration and raw cohort/label checks copied verbatim from the pinned
part2_raw_r_hypervolume.py loader; no R fit or original analysis changes.
Only aggregate summaries may leave the authorized runner.
"""
import argparse
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.special import logsumexp, erf
from analysis.v5 import v143_part2_raw_full_sequence as F
from analysis.v5 import v143_part2_raw_observations as R
from analysis.v5 import part2_rarity_distance as Q
from analysis.v5 import part2_probability_pilot as P
from analysis.v5 import v19_ecological_bridge as E
G,A=Q.G,Q.A
ROOT=G.ROOT
OUT=ROOT/"part2_native_repertoire_breadth"
H=.5
N=32
K=4
DRAWS=16
MC=2048
BOOT=399
SEED=20261210
ANCHORS=("uniform","climate_nearest")
METRICS=("log_single","log_multi","log_gaussian","energy_single","energy_multi",
         "coverage_single","coverage_multi","mean_distance_single","mean_distance_multi",
         "gain_log_multi_single","gain_energy_multi_single","gain_log_multi_gaussian",
         "gain_coverage_multi_single")
TRAITS=list(G.T)
CLIMATE=list(G.VARIABLES)

def load(sp):
    auth=G.authority_source((ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild["_cell"]=G.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=G.background_mesh(auth)
    f=wild.loc[wild.taxon_name==sp].copy()
    f,land,_=G.apply_original_five_CHELSA(f,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=ROOT/"private/rasters")
    m=A.load_three_axis(ROOT/"private/original-measured.csv.gz")
    f=f.drop(columns=[k for k in m if k!="obs_id"],errors="ignore").merge(m,on="obs_id",how="left",validate="one_to_one")
    f=f.sort_values("obs_id",kind="stable")
    env,_=G._background_species_audit(auth,land.dropna(subset=list(G.VARIABLES)),sp,land)
    en=env[env._range=="native"];ei=env[env._range=="introduced"]
    cf=f.dropna(subset=list(G.VARIABLES))
    sn0,si0=[cf[cf.range_state==k] for k in A.RANGES]
    rn,ri=[cf[(cf.range_state==k)&cf.obs_id.isin(ref_ids)] for k in A.RANGES]
    tr,edges,oldnat,oldinv=G._pca_env_2d(en,ei,rn,ri,return_grid=True)
    np.testing.assert_allclose(1-abs(oldnat-oldinv).sum()/2,F.OLD_D[sp],atol=1e-5)
    nat,inv=F.raw_pca(tr,edges,en,ei,sn0,si0)["records"]
    sn,si=[R.eligible(f[f.range_state==k]) for k in A.RANGES]
    assert (len(sn),len(si))==F.COUNTS[sp]
    lab=F.labels(si,tr,edges,nat,inv,"core95")
    assert tuple(int((lab==k).sum()) for k in (0,1,-1))==P.EXPECTED[sp]
    for q in (sn,si):
        np.testing.assert_allclose(q[G.T].to_numpy(float),q[R.cols()].to_numpy(float)[:,[1,0,2]],rtol=0,atol=1e-10)

    sn=sn.copy();si=si.copy()
    sn["core95"]=-2;si["core95"]=lab
    return sn,si

def log_kde(q,x):
    return logsumexp(-cdist(q,x,"sqeuclidean")/(2*H**2),axis=1)-np.log(len(x))-3*np.log(H*np.sqrt(2*np.pi))

def radial_expectation(r,sigma):
    r=np.asarray(r,float)
    z=r/sigma
    safe=np.maximum(z,1e-12)
    v=sigma*(np.sqrt(2/np.pi)*np.exp(-z*z/2)+(z+1/safe)*erf(z/np.sqrt(2)))
    return np.where(z<1e-8,2*sigma*np.sqrt(2/np.pi),v)

def kde_eval(q,x,inds,noise):
    cutoff=np.quantile(log_kde(x[inds]+H*noise,x),.05)
    lp=log_kde(q,x)
    a=radial_expectation(cdist(q,x),H).mean(1)
    b=radial_expectation(cdist(x,x),np.sqrt(2)*H).mean()/2
    return lp,a-b,(lp>=cutoff).astype(float),np.linalg.norm(q-x.mean(0),axis=1)

def gaussian_eval(q,x):
    a=x-x.mean(0)
    cov=a.T@a/len(a)+H**2*np.eye(3)
    l=np.linalg.cholesky(cov)
    z=np.linalg.solve(l,(q-x.mean(0)).T).T
    return -.5*(3*np.log(2*np.pi)+2*np.log(np.diag(l)).sum()+np.sum(z*z,axis=1))

def pair_scores(q,x1,x2,rng):
    inds=rng.integers(0,N,size=MC);noise=rng.normal(size=(MC,3))
    a,e,c,m=kde_eval(q,x1,inds,noise)
    b,f,d,n=kde_eval(q,x2,inds,noise)
    g=gaussian_eval(q,x2)
    return np.column_stack([a,b,g,e,f,c,d,m,n,b-a,e-f,b-g,d-c])

def source_rosters(block,users,eligible):
    by={}
    for b in np.unique(block[eligible]):
        ii=np.flatnonzero(eligible&(block==b))
        roster={}
        for i in ii:roster.setdefault(users[i],[]).append(i)
        if len(roster)>=N:by[int(b)]=roster
    return by

def draw_libraries(by,anchor,users,rng):
    roster=by[anchor]
    ids=rng.choice(sorted(roster),N,replace=False)
    first=np.array([rng.choice(roster[u]) for u in ids])
    second=list(first[:N//K]);used=set(ids[:N//K])
    others=rng.choice(sorted(set(by)-{anchor}),K-1,replace=False)
    for b in others:
        r=by[int(b)]
        choice=rng.choice(sorted(set(r)-used),N//K,replace=False)
        second.extend(rng.choice(r[u]) for u in choice)
        used.update(choice)
    second=np.array(second)
    assert len(first)==len(second)==len(set(users[first]))==len(set(users[second]))==N
    assert np.array_equal(first[:N//K],second[:N//K])
    return first,second

def weighted_scale(x,u):
    w=E.weights(u)
    mu=w@x
    sd=np.sqrt(w@((x-mu)**2))
    if not np.isfinite(sd).all() or (sd<1e-8).any():raise ValueError("DEGENERATE_TRAINING_SCALE")
    return mu,sd

def groups(target,domain):
    if domain=="introduced":
        return {"all":np.ones(len(target),bool),"core95_inside":target.core95.to_numpy()==0,
                "core95_exterior":target.core95.to_numpy()==1}
    return {"all":np.ones(len(target),bool)}

def span(v):
    return float(R.km(cdist(v,v))[np.triu_indices(len(v),1)].mean())

def evaluate(sn,target,domain,index):
    y=sn[TRAITS].to_numpy(float);x=sn[CLIMATE].to_numpy(float)
    q0=target[TRAITS].to_numpy(float);tcl=target[CLIMATE].to_numpy(float)
    u=sn.user_id.to_numpy();tu=target.user_id.to_numpy()
    b=R.block(sn);tb=R.block(target)
    h=E.obs_fold(u);th=E.obs_fold(tu)
    v=R.unit(sn.latitude,sn.longitude)
    masks=groups(target,domain)
    output=[];support=[]
    for block in np.unique(tb):
        tests=[np.flatnonzero((tb==block)&(th==fold)) for fold in (0,1)]
        training=[(b!=block)&(h!=fold) for fold in (0,1)]
        bys=[source_rosters(b,u,tr) for tr in training]
        ok_source=min(map(len,bys))>=K
        eligible={}
        for scope,mask in masks.items():
            tt=[ix[mask[ix]] for ix in tests]
            counts=[len(set(tu[ii])) for ii in tt]
            ok_target=min(counts)>=8 and sum(counts)>=20
            eligible[scope]=ok_source and ok_target
            support.append(dict(scope=scope,records=sum(map(len,tt)),observers=sum(counts),
                           ok_source=ok_source,ok_target=ok_target,eligible=eligible[scope]))
        if not any(eligible.values()):continue
        pieces={}
        for fold,(ix,tr,by) in enumerate(zip(tests,training,bys)):
            assert not set(u[tr])&set(tu[ix])
            assert not np.any(b[tr]==block)
            mu,sd=weighted_scale(y[tr],u[tr])
            cm,cs=weighted_scale(x[tr],u[tr])
            q=(q0[ix]-mu)/sd;z=(y-mu)/sd
            target_centroid=E.weights(tu[ix])@((tcl[ix]-cm)/cs)
            # Equal observers within each candidate block; no target phenotype used.
            centroids={}
            for bb in by:
                jj=np.flatnonzero(tr&(b==bb))
                centroids[bb]=E.weights(u[jj])@((x[jj]-cm)/cs)
            nearest=min(sorted(by),key=lambda k:float(np.sum((centroids[k]-target_centroid)**2)))
            for ai,mode in enumerate(ANCHORS):
                rng=np.random.default_rng(np.random.SeedSequence([SEED,index,int(domain=="introduced"),int(block),fold,ai]))
                vals=np.zeros((len(ix),len(METRICS)));spans=np.zeros(2)
                for _ in range(DRAWS):
                    anchor=int(rng.choice(sorted(by))) if mode=="uniform" else nearest
                    i,j=draw_libraries(by,anchor,u,rng)
                    assert len(set(b[i]))==1 and len(set(b[j]))==K
                    assert not set(u[i])&set(tu[ix]) and not set(u[j])&set(tu[ix])
                    vals+=pair_scores(q,z[i],z[j],rng)/DRAWS
                    spans+=np.array([span(v[i]),span(v[j])])/DRAWS
                assert np.isfinite(vals).all()
                for scope,mask in masks.items():
                    if not eligible[scope]:continue
                    keep=mask[ix];n=len(set(tu[ix][keep]))
                    w=E.weights(tu[ix][keep])
                    item=(n,int(keep.sum()),w@vals[keep],spans,len(by))
                    pieces.setdefault((scope,mode),[]).append(item)
        for (scope,mode),items in pieces.items():
            assert len(items)==2
            n=sum(t[0] for t in items);rec=sum(t[1] for t in items)
            a=sum(t[0]*t[2] for t in items)/n
            s=sum(t[0]*t[3] for t in items)/n
            np.testing.assert_allclose(a[9:],[a[1]-a[0],a[3]-a[4],a[1]-a[2],a[6]-a[5]],atol=1e-10)
            output.append(dict(scope=scope,mode=mode,records=rec,observers=n,values=a,
                               span_single=s[0],span_multi=s[1],source_blocks=min(t[4] for t in items)))
        print(domain,"finished target block count",sum(v["eligible"] for v in support if v["scope"]=="all"),flush=True)
    return output,support

def summarize(sp,domain,rows,support):
    result=[];coverage=[]
    for scope in sorted(set(x["scope"] for x in support)):
        s=[x for x in support if x["scope"]==scope]
        coverage.append(dict(species=sp,domain=domain,scope=scope,blocks_total=len(s),
           records_total=sum(x["records"] for x in s),observer_block_total=sum(x["observers"] for x in s),
           blocks_target_gate=sum(x["ok_target"] for x in s),blocks_source_gate=sum(x["ok_source"] for x in s),
           blocks_eligible=sum(x["eligible"] for x in s),records_eligible=sum(x["records"] for x in s if x["eligible"]),
           observer_block_eligible=sum(x["observers"] for x in s if x["eligible"])))
        for mode in ANCHORS:
            a=[x for x in rows if x["scope"]==scope and x["mode"]==mode];n=len(a)
            assert n==coverage[-1]["blocks_eligible"]
            means=np.full(len(METRICS),np.nan);lo=means.copy();hi=means.copy()
            if n>=3:
                z=np.stack([x["values"] for x in a]);means=z.mean(0)
                if n>=8:
                    bs=np.random.default_rng(SEED).integers(0,n,size=(BOOT,n))
                    lo,hi=np.quantile(z[bs].mean(1),[.025,.975],axis=0)
            for j,m in enumerate(METRICS):
                result.append(dict(species=sp,domain=domain,scope=scope,anchor=mode,metric=m,
                    blocks=n,records=sum(x["records"] for x in a),observer_block_count=sum(x["observers"] for x in a),
                    estimate=means[j],lo=lo[j],hi=hi[j],status="conditional_pointwise" if n>=8 else ("descriptive_only" if n>=3 else "insufficient_support"),
                    min_source_blocks=min((x["source_blocks"] for x in a),default=0),
                    avg_source_span_single_km=float(np.mean([x["span_single"] for x in a])) if n>=3 else np.nan,
                    avg_source_span_multi_km=float(np.mean([x["span_multi"] for x in a])) if n>=3 else np.nan))
    return result,coverage

def self_test():
    rng=np.random.default_rng(9)
    u=np.array([str(j) for j in range(40)]*5)
    b=np.repeat(np.arange(5),40)
    by=source_rosters(b,u,np.ones(len(u),bool))
    i,j=draw_libraries(by,0,u,rng)
    assert len(set(b[i]))==1 and len(set(b[j]))==4 and len(set(u[j]))==32
    # Noncentral chi expectation vs independent Monte Carlo, zero limit.
    r=np.array([0.,.000000001,.2,1.,3.]);s=.5
    p=rng.normal(size=(200000,3))*s
    e=np.array([np.linalg.norm(p+[v,0,0],axis=1).mean() for v in r])
    np.testing.assert_allclose(radial_expectation(r,s),e,atol=.01)
    x=rng.normal(size=(N,3));q=rng.normal(size=(40,3))
    p=pair_scores(q,x,x,rng)
    np.testing.assert_allclose(p[:,[9,10,12]],0,atol=1e-12)
    # Identical input scores, moment-match covariance positive; synthetic gates.
    assert np.isfinite(p).all()
    a,c=summarize("synthetic","native_pseudo",[],[dict(scope="all",records=10,observers=10,ok_source=False,ok_target=False,eligible=False)])
    assert len(a)==2*len(METRICS) and c[0]["blocks_eligible"]==0
    print("PASS paired unique-observer libraries, Gaussian energy, identical-score and support identities",flush=True)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--species",choices=("arvense","vulgare"))
    p.add_argument("--self-test",action="store_true")
    args=p.parse_args()
    if args.self_test:self_test();return
    if not args.species:p.error("--species required")
    sp="Cirsium "+args.species
    sn,si=load(sp)
    index=int(args.species=="vulgare")
    out=[];support=[]
    for domain,target in (("introduced",si),("native_pseudo",sn)):
        rows,gates=evaluate(sn,target,domain,index)
        a,b=summarize(sp,domain,rows,gates);out.extend(a);support.extend(b)
    OUT.mkdir(parents=True,exist_ok=True)
    for name,rows in (("scores",out),("support",support)):
        df=pd.DataFrame(rows)
        assert not set(df)&{"obs_id","user_id","latitude","longitude","block","observer"}
        df.to_csv(OUT/(name+".csv"),index=False)
        print(df.to_string(index=False),flush=True)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",species=sp,native=len(sn),introduced=len(si),
       source_contract="pinned raw R loader + exact cohort/climate label replays",train="native other blocks and opposite global observer fold",
       sample_budget=N,source_blocks_multi=K,draws=DRAWS,h=H,mc=MC,bootstrap=BOOT,
       primary="uniform anchor paired multi minus single joint log predictive density",
       secondary="energy gain, moment matched Gaussian, MC 95% mass coverage; climate centroid anchored sensitivity",
       limitations="conditional retrospective predictive transfer, no ancestral source, selection, fitness or causal invasion inference; target blocks conditional on libraries",aggregate_only=True),indent=2)+"\n")
if __name__=="__main__":main()
