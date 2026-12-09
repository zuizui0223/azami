"""Matched Wendland C2 sensitivity to the completed climate-free Matern pilot."""
import argparse, gc, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize, brentq
from scipy.spatial import cKDTree
from analysis.v5 import trait_only_spatial_support as P

REFERENCE=Path("analysis/v5/results/trait_only_spatial_support")
# phi_{3,1}(r)=(1-r)_+^4(1+4r), positive definite on R^3, so restriction to
# embedded spherical coordinates remains positive definite.
# Use the SAME effective parameter scale as the original Matern: latent
# correlation is .1 at P.PRACTICAL*scale in chord kilometres.
W01=brentq(lambda x:(1-x)**4*(1+4*x)-.1,0.,1.)
SUPPORT_MULT=P.PRACTICAL/W01

def wendland(d,scale):
    r=np.asarray(d,float)/(SUPPORT_MULT*scale)
    q=np.maximum(0.,1.-r)
    return q**4*(1.+4.*np.minimum(r,1.))

def chord_to_arc(d):
    return 2*P.EARTH*np.arcsin(np.clip(np.asarray(d)/(2*P.EARTH),0.,1.))

def gram(t,ratio,scale):
    if ratio==0:return t["gram"],0.
    A=t["A"];G=np.zeros((2,2));ld=0.
    for start,end,idx,ok,d,dd in t["chunks"]:
        K=ratio*wendland(dd,scale)*ok[:,:,None]*ok[:,None,:]
        m=idx.shape[1];K[:,np.arange(m),np.arange(m)]+=1.
        c=ratio*wendland(d,scale)*ok
        alpha=np.linalg.solve(K,c[...,None])[...,0]
        v=1.+ratio-np.sum(alpha*c,axis=1)
        if np.any(v<=0) or not np.isfinite(v).all():raise FloatingPointError("innovation variance")
        white=(A[start:end]-np.einsum("nm,nmp->np",alpha,A[np.maximum(idx,0)]))/np.sqrt(v[:,None])
        G+=white.T@white;ld+=np.log(v).sum()
    return G,float(ld)

def evaluate(T,ratio,scale):
    rss=0.;ld=0.;df=0;mu={}
    for t in T:
        G,d=gram(t,ratio,scale);a,b,c=G[0,0],G[0,1],G[1,1]
        s=c-b*b/a
        if s < -1e-8:raise FloatingPointError("negative residual sum")
        rss+=max(0.,s);ld+=d+np.log(a);df+=t["n"]-1;mu[t["group"]]=b/a
    if df<=0 or rss<=0:raise FloatingPointError("REML degrees of freedom")
    nugget=rss/df
    return dict(objective=float(df*(np.log(nugget)+1)+ld),nugget=float(nugget),df=df,mu=mu)

def fit(T):
    n=sum(t["n"] for t in T)
    def objective(q):
        try:return evaluate(T,*np.exp(q))["objective"]/n
        except (FloatingPointError,np.linalg.LinAlgError,ValueError):return 1e20
    # Original effective-distance starts; a fixed short-distance start guards
    # against flat compact-support likelihoods, chosen before looking at data.
    starts=((.2,10.),(1.,500.),(.2,1.))
    runs=[minimize(objective,np.log(q),method="L-BFGS-B",bounds=P.BOUNDS,
                   options=dict(maxiter=120,ftol=1e-10,gtol=2e-6,eps=1e-4,maxls=30)) for q in starts]
    valid=[x for x in runs if x.success and np.isfinite(x.fun) and x.fun<1e19]
    f=min(valid or runs,key=lambda z:z.fun)
    ratio,scale=np.exp(f.x);det=evaluate(T,ratio,scale);null=P.evaluate(T,0.,1.)
    radius=SUPPORT_MULT*scale
    finite=radius<=2*P.EARTH
    diag=dict(converged=bool(len(valid)),converged_starts=len(valid),
        start_objective_gap=float((max(x.fun for x in runs)-min(x.fun for x in runs))*n),
        boundaries=int(sum(abs(v-lo)<1e-3 or abs(v-hi)<1e-3 for v,(lo,hi) in zip(f.x,P.BOUNDS))),
        optimizer_evaluations=sum(int(x.nfev) for x in runs),
        ratio=float(ratio),scale_chord_km=float(scale),
        correlation_01_great_circle_km=float(chord_to_arc(P.PRACTICAL*scale)),
        support_chord_km=float(radius),support_great_circle_km=float(chord_to_arc(radius)) if finite else np.nan,
        finite_support_within_sphere=bool(finite),
        spatial_variance=det["nugget"]*ratio,nugget=det["nugget"],
        spatial_share=ratio/(1+ratio),reml_objective=det["objective"],
        nonspatial_objective=null["objective"],objective_gain=null["objective"]-det["objective"],
        residual_df=det["df"])
    return diag,det

def predict(train,held,ratio,scale,mu):
    k=min(P.M,len(train["y"]));tree=cKDTree(train["points"])
    q=held["points"];out=[];nearest=[]
    for start in range(0,len(q),1024):
        p=q[start:start+1024]
        ds,ix=tree.query(p,k=k,workers=1)
        ix=np.asarray(ix).reshape(len(p),k);ds=np.asarray(ds).reshape(len(p),k)
        near=train["points"][ix]
        dd=np.linalg.norm(near[:,:,None,:]-near[:,None,:,:],axis=-1)*P.EARTH
        K=ratio*wendland(dd,scale);K[:,np.arange(k),np.arange(k)]+=1.
        c=ratio*wendland(ds*P.EARTH,scale)
        w=np.linalg.solve(K,c[...,None])[...,0]
        out.append(mu+np.sum(w*(train["y"][ix]-mu),axis=1))
        nearest.append(chord_to_arc(ds[:,0]*P.EARTH))
    return np.concatenate(out),np.concatenate(nearest)

def win_counts(challenger,reference):
    # Distinguish roundoff ties from genuine numerical improvements, in raw
    # trait squared units. This is a numerical tolerance, not an ecological
    # threshold or a relaxed RMSE/replay tolerance.
    a,b=np.asarray(challenger,float),np.asarray(reference,float)
    if not np.isfinite(a).all() or not np.isfinite(b).all():
        return dict(strict=np.nan,clear=np.nan,ties=np.nan)
    tol=64*np.finfo(float).eps*np.maximum(1.,np.maximum(abs(a),abs(b)))
    d=b-a
    return dict(strict=int((d>0).sum()),clear=int((d>tol).sum()),ties=int((abs(d)<=tol).sum()))

def paired_cv(train,held,old,md,wd,wdet,unit):
    rows=[];nrec=0
    for i,(t,h) in enumerate(zip(train,held,strict=True)):
        if not len(h["y"]):continue
        y=P.loc_mean(h["y"],h["inv"])
        base=P.loc_mean(t["y"],t["inv"]).mean()
        mm=md["mu"].get(i,float(t["y"].mean()))
        wm=wdet["mu"].get(i,float(t["y"].mean()))
        m,dist=P.predict(t,h,float(old.ratio),float(old.scale_chord_km),mm)
        m=P.loc_mean(m,h["inv"]);dist=P.loc_mean(dist,h["inv"])
        if wd["converged"]:
            w,d=predict(t,h,wd["ratio"],wd["scale_chord_km"],wm)
            w=P.loc_mean(w,h["inv"])
            np.testing.assert_allclose(P.loc_mean(d,h["inv"]),dist,atol=1e-10)
        else:w=np.full(len(y),np.nan)
        vals=[np.mean((y-v)**2*unit**2) for v in (base,mm,m,wm,w)]
        rows.append(vals+[len(y),np.mean(np.abs(y-m))*unit,np.mean(np.abs(y-w))*unit,
                          np.mean(np.abs(y-base))*unit,np.median(dist),
                          np.mean(dist<wd["support_great_circle_km"]) if wd["finite_support_within_sphere"] else 1.])
        nrec+=len(h["y"])
    a=np.asarray(rows);mass=a[:,5]
    b,mg,m,wg,w=a[:,:5].mean(0)
    mc=win_counts(a[:,2],a[:,0]);wc=win_counts(a[:,4],a[:,0]);wmc=win_counts(a[:,4],a[:,2])
    return dict(taxa=len(a),held_records=nrec,held_locations=int(mass.sum()),
        rmse_taxon_equal_mean=np.sqrt(b),rmse_matern_gls=np.sqrt(mg),rmse_matern=np.sqrt(m),
        rmse_wendland_gls=np.sqrt(wg),rmse_wendland=np.sqrt(w),
        matern_skill_vs_mean=1-m/b,wendland_skill_vs_mean=1-w/b,
        wendland_skill_vs_own_gls=1-w/wg,
        wendland_skill_vs_matern=1-w/m,
        matern_location_weighted_skill=1-np.average(a[:,2],weights=mass)/np.average(a[:,0],weights=mass),
        wendland_location_weighted_skill=1-np.average(a[:,4],weights=mass)/np.average(a[:,0],weights=mass),
        fraction_taxa_wendland_better_than_matern=wmc["clear"]/len(a),
        fraction_taxa_matern_better_than_mean=mc["clear"]/len(a),
        fraction_taxa_wendland_better_than_mean=wc["clear"]/len(a),
        matern_strict_win_count=mc["strict"],matern_clear_win_count=mc["clear"],matern_numerical_ties=mc["ties"],
        wendland_strict_win_count=wc["strict"],wendland_clear_win_count=wc["clear"],wendland_numerical_ties=wc["ties"],
        wendland_vs_matern_strict_win_count=wmc["strict"],wendland_vs_matern_clear_win_count=wmc["clear"],
        wendland_vs_matern_numerical_ties=wmc["ties"],
        mae_matern=a[:,6].mean(),mae_wendland=a[:,7].mean(),mae_baseline=a[:,8].mean(),
        median_taxon_median_nearest_km=np.median(a[:,9]),
        mean_taxon_fraction_held_locations_with_neighbour_in_wendland_support=a[:,10].mean())

def selftest():
    P.selftest()
    w=win_counts([1.,1.-1e-16,.8,1.2],[1.,1.,1.,1.])
    assert w==dict(strict=2,clear=1,ties=2)
    scale=20.
    np.testing.assert_allclose(wendland(np.array([0.,P.PRACTICAL*scale,SUPPORT_MULT*scale,2*SUPPORT_MULT*scale]),scale),[1.,.1,0.,0.],atol=1e-12)
    pts,inv,n=P.points_and_ids(np.array([[0.,0.],[0.,.1],[0.,.2],[0.,.3],[0.,1.]]))
    y=np.array([1.,2.,-.3,.7,.8]);g=dict(y=y,points=pts,inv=inv)
    T=P.prepare([g],P.SEED);G,ld=gram(T[0],.6,scale)
    K=np.eye(len(y))+.6*wendland(np.linalg.norm(pts[:,None,:]-pts[None,:,:],axis=2)*P.EARTH,scale)
    A=np.column_stack([np.ones(len(y)),y])
    np.testing.assert_allclose(G,A.T@np.linalg.solve(K,A),atol=1e-9)
    np.testing.assert_allclose(ld,np.linalg.slogdet(K)[1],atol=1e-9)
    h=dict(y=np.array([0.]),points=P.B.xyz(np.array([[0.,90.]])),inv=np.array([0]))
    pred,_=predict(g,h,.6,scale,1.23)
    np.testing.assert_allclose(pred,[1.23],atol=1e-12)
    print("PASS Wendland C2 cutoff, matched correlation distance, dense covariance and far-field mean",flush=True)

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--self-test",action="store_true")
    for k in ("source","receipt","out"):ap.add_argument("--"+k,type=Path)
    a=ap.parse_args();selftest()
    if a.self_test:return
    ref=pd.read_csv(REFERENCE/"spatial_parameters_log_precision.csv").set_index(["trait","scope"],verify_integrity=True)
    cv=pd.read_csv(REFERENCE/"location_holdout_log_precision.csv").set_index("trait",verify_integrity=True)
    assert len(ref)==6 and len(cv)==3
    exact=json.loads((REFERENCE/"matern_original_json_precision.json").read_text())
    assert exact["run"]==48232511497 and exact["job"]==148059595130
    assert set(exact["fit"])=={t+"/"+s for t in P.TRAITS for s in ("full","training")}
    assert set(exact["holdout"])==set(P.TRAITS)
    # Cross-check exact JSON log against the already archived printed tables.
    for (trait,scope),old in ref.iterrows():
        for name in ("ratio","scale_chord_km","nugget","reml_objective","spatial_share"):
            np.testing.assert_allclose(exact["fit"][trait+"/"+scope][name],old[name],rtol=2e-9,atol=1e-10)
    joint,prov=P.load_source(a.source,a.receipt,P.B.EXTRA)
    assert len(joint)==157822 and joint.accepted_key.nunique()==242
    roster=set(joint.accepted_key);del joint
    single,_=P.trait_cohorts(a.source)
    parameters=[];validation=[];replay=[]
    for k,trait in enumerate(P.TRAITS):
        df=single[trait];df=df[df.accepted_key.isin(roster)]
        assert len(df)==P.EXPECTED[k] and set(df.accepted_key)==roster
        raw=[]
        for i,(_,g) in enumerate(df.groupby("accepted_key",sort=True)):
            pts,inv,n=P.points_and_ids(g[["latitude","longitude"]].to_numpy(float))
            raw.append(dict(y=g[P.B.PHENOTYPE[k]].to_numpy(float),points=pts,inv=inv,
                            locations=n,keep=P.split_locations(inv,n,P.SEED+10000*k+i)))
        assert sum(g["locations"] for g in raw)==P.LOCATIONS[k]
        for scope in ("full","training"):
            data=[P.subset(g,np.ones(len(g["y"]),bool) if scope=="full" else g["keep"]) for g in raw]
            all_y=np.concatenate([g["y"] for g in data]);center=float(all_y.mean());unit=float(all_y.std())
            groups=[dict(y=(g["y"]-center)/unit,points=g["points"],inv=g["inv"]) for g in raw]
            train=[P.subset(g,np.ones(len(g["y"]),bool) if scope=="full" else r["keep"]) for g,r in zip(groups,raw,strict=True)]
            T=P.prepare(train,P.SEED+10000*k)
            old=ref.loc[(trait,scope)].copy()
            for name,value in exact["fit"][trait+"/"+scope].items():
                if name in old.index:old[name]=value
            assert int(old.records)==len(all_y) and int(old.contributing_taxa)==len(T)
            md=P.evaluate(T,float(old.ratio),float(old.scale_chord_km))
            np.testing.assert_allclose([unit,md["objective"],md["nugget"],md["df"]],
                [old.scale_unit,old.reml_objective,old.nugget,old.residual_df],rtol=1e-8,atol=1e-8)
            replay.append(dict(trait=trait,scope=scope,records=len(all_y),matern_objective=md["objective"],
                               archived_matern_objective=old.reml_objective,matern_nugget=md["nugget"]))
            wd,wdet=fit(T)
            parameters.append(dict(trait=trait,scope=scope,records=len(all_y),contributing_taxa=len(T),scale_unit=unit,
                matern_spatial_share=old.spatial_share,matern_correlation_01_km=old.correlation_01_great_circle_km,
                matern_reml_objective=md["objective"],wendland_minus_matern_objective=wdet["objective"]-md["objective"],**wd))
            if scope=="training":
                held=[P.subset(g,~r["keep"]) for g,r in zip(groups,raw,strict=True)]
                v=paired_cv(train,held,old,md,wd,wdet,unit);c=cv.loc[trait]
                ec=exact["holdout"][trait]
                assert (v["taxa"],v["held_records"],v["held_locations"])==(int(c.taxa),int(c.held_records),int(c.held_locations))
                archived=int(round(ec["fraction_taxa_improved"]*v["taxa"]))
                np.testing.assert_allclose(archived/v["taxa"],c.fraction_taxa_improved,atol=1e-9,rtol=0)
                # Original strict count must fall within the roundoff-ambiguous
                # interval of the exact-parameter replay, not an arbitrary +/-1.
                assert v["matern_clear_win_count"]<=archived<=v["matern_clear_win_count"]+v["matern_numerical_ties"],"MATERN_WIN_COUNT_OUTSIDE_NUMERICAL_TIES"
                v["archived_matern_strict_win_count"]=archived
                print("MATERN_WIN_REPLAY",trait,archived,v["matern_strict_win_count"],v["matern_clear_win_count"],v["matern_numerical_ties"],flush=True)
                for x,y in (("rmse_taxon_equal_mean","rmse_taxon_equal_mean"),("rmse_matern_gls","rmse_taxon_gls"),
                    ("rmse_matern","rmse_gp"),("matern_skill_vs_mean","mse_skill_vs_equal_mean"),
                    ("matern_location_weighted_skill","location_weighted_mse_skill"),
                    ("mae_matern","mae_gp"),
                    ("mae_baseline","mae_baseline"),("median_taxon_median_nearest_km","median_taxon_median_nearest_km")):
                    np.testing.assert_allclose(v[x],c[y],rtol=2e-7,atol=2e-8)
                validation.append(dict(trait=trait,**v))
                print("PASS matched historical Matern holdout metrics",trait,flush=True)
            print("PASS matched Wendland fit attempted",trait,scope,flush=True)
            del T,train,groups;gc.collect()
    a.out.mkdir(parents=True,exist_ok=False)
    for name,rows in (("kernel_parameters",parameters),("paired_holdout",validation),("matern_replay",replay)):
        f=pd.DataFrame(rows);assert not set(f)&{"accepted_key","user_id","latitude","longitude","obs_id"}
        f.to_csv(a.out/(name+".csv"),index=False)
        print(name.upper()+"_BEGIN\n"+f.to_csv(index=False,float_format="%.10g")+name.upper()+"_END",flush=True)
    (a.out/"receipt.json").write_text(json.dumps(dict(status="WENDLAND_MATCHED_PILOT_COMPLETE",source=prov,
        roster=242,climate_used_in_fit=False,old_matern_parameters_replayed=6,old_holdout_replayed=3,
        covariance="Wendland C2 phi_3,1 on Euclidean chord distances in R3; matched latent correlation .1 parameterization and bounds",
        support_multiplier=float(SUPPORT_MULT),neighbors=P.M,extra_fixed_short_scale_start=True,
        matern_parameter_source="original unrounded FIT/VALIDATION JSON log of run 48232511497, cross-checked against archived tables",
        win_count_policy="exact-parameter replay; same elementwise squared-error arithmetic as original; numerical ties 64 machine eps * max(1,abs(raw-unit MSEs)); archive strict count, replay strict count, clear count and tie count; old strict count must be in [clear,clear+ties]; continuous replay tolerances unchanged",
        validation="same exact coordinate splits, same observations, same shared-intercept REML and local 15-neighbour approximation; archived Matern fitted parameters replayed, not reoptimized",
        limitations="Fixed support is a covariance-model cutoff, not a verified population boundary or optimal cell radius. Small held-out interpolation gains not a regional-mean or observer validation. One pooled kernel per trait, record-weighted REML, same-source exploratory comparison, no uncertainty intervals or climate-response fits. No selection of kernel by environmental association."
        ),indent=2)+"\n")
if __name__=="__main__":main()
