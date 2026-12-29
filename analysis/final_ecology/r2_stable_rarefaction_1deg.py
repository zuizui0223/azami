"""R2 1-degree seed/stability trial without altering historical main analysis.

Frozen before fit: two full complete-case panels, three fixed independent draw
schedules, nested prefixes 24/100/500/1000 per schedule, all 15 coefficients.
Each cell's independent random priority is keyed by taxon + 1° cell + schedule,
so adding another species cannot change a species' draws, and shared cells keep
the same priorities when measurement eligibility differs. Choosing 8 smallest
i.i.d. priorities is uniform sampling without replacement. Historical climate
gate, scaling, pair weights, projection and covariance model are unchanged.
No selecting seeds, endpoints or methods by significance.
"""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests
from analysis.v5 import part1_v143_v18_regional_covariance as M
from r2_original_complete import prepare

SEEDS=(20261109,20261110,20261111)
PREFIX=(24,100,500,1000)
N=max(PREFIX)
KEYS=["accepted_key","_latcell","_loncell"]

def setup(d):
    c,_=M.geo_aggregate(d,1,M.EXTRA)
    z,_=M.standardise_cells(c,M.EXTRA)
    taxa=M.h.eligible_taxa(z);keys=[];cell_keys=[]
    for t,(k,g) in zip(taxa,z.groupby("accepted_key",sort=True),strict=True):
        assert t["taxon"]==str(k);keys.append(k)
        t["x"]=np.column_stack([t["x"],g[["_z6","_z7"]].to_numpy()])
        t["geo"]=g[["latitude","longitude"]].to_numpy()
        cell_keys.append([(str(k),int(a),int(b)) for a,b in g[["_latcell","_loncell"]].to_numpy()])
    return c,taxa,keys,cell_keys

def priority(seed,key):
    # Independent stream per stable cell key; no Python process hash or
    # iteration-order dependence. Same key has exactly same N uniforms.
    msg=json.dumps(["azami-r2-cell-priority-v1",seed,*key],separators=(",",":")).encode()
    s=int.from_bytes(hashlib.sha256(msg).digest()[:16],"big")
    return np.random.default_rng(s).random(N)

def keyed_draws(seed,cell_keys):
    out=[]
    for cells in cell_keys:
        u=np.stack([priority(seed,k) for k in cells],axis=1)
        ix=np.argpartition(u,7,axis=1)[:,:8]
        out.append(np.sort(ix,axis=1))
    return np.stack(out,axis=1)  # draw x taxon x 8

def sequential_draws(taxa):
    rng=np.random.default_rng(20261109)
    return np.asarray([[rng.choice(len(t["x"]),8,replace=False) for t in taxa] for _ in range(24)])

def cross_pairs(taxa):
    sector=np.array([t["sector"] for t in taxa])
    i,j=np.triu_indices(len(taxa),1)
    mask=sector[i]!=sector[j]
    i,j=i[mask],j[mask]
    types=np.minimum(sector[i],sector[j])*3+np.maximum(sector[i],sector[j])
    return sector,i,j,types

def pairs_fast(x,i,j,types):
    # Same l2 norm and all three historical support tests, batched across pairs.
    # Verified against M.climate_pair_indices on each legacy draw and selected
    # keyed draws from each panel/schedule.
    matched=np.linalg.norm(x[i,:,None,:]-x[j,None,:,:],axis=3)<=M.THRESH
    ok=((matched.sum((1,2))>=M.h.MIN_ANALOG_CELL_PAIRS)&
        (matched.any(axis=2).sum(1)>=M.h.MIN_DISTINCT_CELLS_PER_SIDE)&
        (matched.any(axis=1).sum(1)>=M.h.MIN_DISTINCT_CELLS_PER_SIDE))
    count=int(ok.sum())
    status=("no_analogous_pair_support" if count==0 else
            "qualified" if count>=M.h.MIN_ELIGIBLE_TAXON_PAIRS and
            np.unique(types[ok]).size>=M.h.MIN_SECTOR_PAIR_TYPES else "insufficient_analogue_pairs")
    return i[ok],j[ok],status

def snapshots(taxa,draws,prefix,check_all=False):
    sector,pi,pj,types=cross_pairs(taxa)
    L=[np.zeros((5,len(t["x"]))) for t in taxa]
    success=0;pair_sum=0;represented=set();out={}
    for r,ix in enumerate(draws,1):
        x=np.stack([t["x"][p] for t,p in zip(taxa,ix,strict=True)])
        i,j,status=pairs_fast(x,pi,pj,types)
        if check_all or r in (1,24,100,500,1000):
            a,b,s=M.climate_pair_indices(x,sector)
            np.testing.assert_array_equal(i,a);np.testing.assert_array_equal(j,b)
            assert status==s
        if status=="qualified":
            count=len(i);degree=np.bincount(np.r_[i,j],minlength=len(taxa))
            success+=1;pair_sum+=count;represented.update(np.flatnonzero(degree).tolist())
            for k,p in enumerate(ix):
                L[k][:,p]+=(x[k]-x[k].mean(0)).T*(degree[k]/(8*count))
        if r in prefix:
            out[r]=( [s.copy() for s in L],success,pair_sum,set(represented) )
    return out

def finalise(taxa,acc):
    L,success,pair_sum,represented=acc
    assert success>=M.h.MIN_SUCCESSFUL_DRAWS
    A=sum(s@t["x"] for s,t in zip(L,taxa,strict=True))/success
    A=(A+A.T)/2
    assert np.linalg.cond(A)<1e8
    L=[np.linalg.solve(A,s/success) for s in L]
    np.testing.assert_allclose(sum(s@t["x"] for s,t in zip(L,taxa,strict=True)),np.eye(5),atol=1e-10)
    for s in L:np.testing.assert_allclose(s.sum(1),0,atol=1e-10)
    b=sum(s@t["y"] for s,t in zip(L,taxa,strict=True))
    return b,L,dict(qualified_draws=success,mean_pairs_per_draw=pair_sum/success,represented_taxa=len(represented))

def combine(accs):
    return ([sum(q[0][i] for q in accs) for i in range(len(accs[0][0]))],
            sum(q[1] for q in accs),sum(q[2] for q in accs),set.union(*(q[3] for q in accs)))

def main(source,receipt,new,out):
    out.mkdir(parents=True,exist_ok=False)
    raw,panels=prepare(source,receipt,new,out)
    ref=pd.read_csv(Path(__file__).parent/"original_complete_results/r2_original_complete.csv").query('degrees==1')
    mp0=pd.read_csv(M.S.MAP);mp=dict(zip(mp0.species,mp0.scheme+":"+mp0.section))
    point=[];infer=[];diag=[];support=[]
    # A direct ordering invariance check; a species' draws do not change
    # when another taxon is inserted. Actual same cell priorities across
    # panels follow from key determinism.
    panel_info={arm:setup(panels[arm]) for arm in ("original_full","final_full")}
    for arm,(c,taxa,keys,cell_keys) in panel_info.items():
        expected=(63,7117,153843) if arm=="original_full" else (63,7139,154462)
        assert (len(taxa),len(c),int(c.n_photos.sum()))==expected
        legacy,sL,sup=M.projection(taxa)
        baseline=finalise(taxa,snapshots(taxa,sequential_draws(taxa),(24,),True)[24])
        np.testing.assert_allclose(legacy,baseline[0],atol=1e-10)
        for a,b in zip(sL,baseline[1],strict=True):np.testing.assert_allclose(a,b,atol=1e-10)
        for j,axis in enumerate(M.B.AXES):
            for k,trait in enumerate(M.TRAITS):
                q=ref[(ref.cohort==arm)&(ref.axis==axis)&(ref.trait==trait)]
                np.testing.assert_allclose(legacy[j,k],float(q.beta.iloc[0]),atol=1e-10)
                point.append(dict(cohort=arm,method="legacy",schedule="legacy",draws_per_schedule=24,total_draws=24,
                                  trait=trait,axis=axis,beta=legacy[j,k]))
        sch=[]
        projections={}
        for seed in SEEDS:
            draws=keyed_draws(seed,cell_keys)
            # Removing first taxon must not alter any remaining draws.
            np.testing.assert_array_equal(draws[:,1:,:],keyed_draws(seed,cell_keys[1:]))
            snaps=snapshots(taxa,draws,PREFIX)
            sch.append(snaps)
            print("keyed schedule",arm,seed,"complete",flush=True)
            for n in PREFIX:
                b,L,s=finalise(taxa,snaps[n])
                support.append(dict(cohort=arm,schedule=str(seed),draws_per_schedule=n,total_draws=n,**s))
                if n==N:projections[(str(seed),n)]=(b,L)
                for j,a in enumerate(M.B.AXES):
                    for k,t in enumerate(M.TRAITS):
                        point.append(dict(cohort=arm,method="keyed",schedule=str(seed),draws_per_schedule=n,total_draws=n,
                                          trait=t,axis=a,beta=b[j,k]))
            pd.DataFrame(point).to_csv(out/"point_estimates.csv",index=False)
        for n in PREFIX:
            b,L,s=finalise(taxa,combine([q[n] for q in sch]))
            projections[("pooled",n)]=(b,L)
            support.append(dict(cohort=arm,schedule="pooled",draws_per_schedule=n,total_draws=n*len(SEEDS),**s))
            for j,a in enumerate(M.B.AXES):
                for k,t in enumerate(M.TRAITS):
                    point.append(dict(cohort=arm,method="keyed",schedule="pooled",draws_per_schedule=n,
                                      total_draws=n*len(SEEDS),trait=t,axis=a,beta=b[j,k]))
        pd.DataFrame(point).to_csv(out/"point_estimates.csv",index=False)
        pd.DataFrame(support).to_csv(out/"support.csv",index=False)
        # Same response-specific covariance fit on ALL regional cells; reuse the
        # fit across projections because draw choice never entered that fit.
        lab=M.resolve(raw,keys,mp)
        for k,trait in enumerate(M.TRAITS):
            seed=20261208+10000*k
            T=M.H.prepare([dict(z=np.column_stack([t["x"],t["y"][:,k]]),geo=t["geo"]) for t in taxa],lab,seed,M.H.M)
            theta,det,dg,variances,scale=M.H.estimate(T,True)
            good=bool(dg["converged"] and np.isfinite(theta).all() and np.isfinite(det["nugget"]))
            diag.append(dict(cohort=arm,trait=trait,scale=scale,nugget=det["nugget"],**dg))
            if good:
                oldcv,_=M.projection_cov(T,sL,theta,det["nugget"],seed)
                oldse=np.sqrt(np.maximum(np.diag(oldcv),0))
                q=ref[(ref.cohort==arm)&(ref.trait==trait)].set_index("axis").loc[list(M.B.AXES)]
                np.testing.assert_allclose(oldse,q.se.to_numpy(),atol=1e-7,rtol=1e-6)
            for (schedule,n),(beta,L) in projections.items():
                se=np.full(5,np.nan)
                if good:
                    cv,_=M.projection_cov(T,L,theta,det["nugget"],seed)
                    se=np.sqrt(np.maximum(np.diag(cv),0))
                for j,a in enumerate(M.B.AXES):
                    b=beta[j,k];s=se[j]
                    infer.append(dict(cohort=arm,schedule=schedule,draws_per_schedule=n,
                        total_draws=n*(len(SEEDS) if schedule=="pooled" else 1),trait=trait,axis=a,
                        beta=b,se=s,lo=b-norm.ppf(.975)*s,hi=b+norm.ppf(.975)*s,
                        p_two_sided=2*norm.sf(abs(b/s)) if s>0 else np.nan,converged=good))
            tab=pd.DataFrame(infer);tab["holm15_p"]=np.nan
            for _,g in tab.groupby(["cohort","schedule","draws_per_schedule"]):
                if len(g)==15 and g.p_two_sided.notna().all():
                    tab.loc[g.index,"holm15_p"]=multipletests(g.p_two_sided,method="holm")[1]
            tab.to_csv(out/"conditional_intervals.csv",index=False)
            pd.DataFrame(diag).to_csv(out/"diagnostics.csv",index=False)
            print("covariance complete",arm,trait,good,flush=True)
    p=pd.DataFrame(point)
    q=p.query('method=="keyed" and schedule!="pooled"')
    stab=q.groupby(["cohort","draws_per_schedule","trait","axis"]).beta.agg(["mean","std","min","max"]).reset_index()
    stab["range"]=stab["max"]-stab["min"]
    stab.to_csv(out/"schedule_stability.csv",index=False)
    assert len(p)==2*(1+4*4)*15 and len(infer)==2*7*15
    (out/"receipt.json").write_text(json.dumps(dict(
        grain_degrees=1,cohorts=list(panel_info),fixed_schedules=SEEDS,prefixes=PREFIX,
        exact_legacy_projection_and_covariance_reproduced=True,
        climate_gate_batch_equivalence_tested=True,draws_order_independent=True,
        cell_key_priorities_shared=True,all_axes_reported=True,
        intervals="conditional model-based, same historical covariance; schedule spread separately",
        pooled="sum raw projection contributions over all three schedules before normalization",
        no_main_change=True),indent=2))
    print("PASS all fixed schedule checkpoints and conditional intervals",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("source","receipt","new","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();main(a.source,a.receipt,a.new,a.out)
