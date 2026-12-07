"""Does the shift in BIO15 occupancy reproduce continuous chroma redistribution?

Fixed, unpaired C. vulgare analysis on the entire 1-degree introduced cohort.
Common conditional distribution p(C*|BIO15) fitted to all introduced cells;
standardize to each observed climate distribution (analogous, novel).
Observed target curves use exactly the same cells, equal cell weights.
No trait categories or geographic pairing, no tuning on outcomes.
Region holdout tests generalization; region bootstrap quantifies the descriptive
transport and residual. Association/composition, not a fitness model.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.special import ndtr
from analysis.v5 import supervisor_allcell_water_chroma as ac
from analysis.v5.phenotype_redistribution import cellkeys, weighted_quantile

w=ac.w
ROOT=ac.ROOT
OUT=ROOT/"supervisor_seasonality_distribution_transport"
SPECIES="Cirsium vulgare"
AXIS="chelsa_bio15"
CLIMATE_BW=10.0  # fixed half of prior 20-unit reporting scale
TRAIT_BW_NATIVE_SD=.25  # same fixed scale as prior continuous enrichment
BOOT=499
SEED=20261207

def kernel(x,ref):
    return np.exp(-.5*((np.asarray(x)[:,None]-np.asarray(ref)[None,:])/CLIMATE_BW)**2)

def transport_weights(K, target, counts):
    # counts: n cells x B region-bootstrap multiplicities; columns independent.
    # Average the common continuous conditional distributions under the climate
    # distribution of target cells. Training cohort = all cells (incl. mixed).
    C=np.asarray(counts,float)
    T=C*np.asarray(target,bool)[:,None]
    den=K@C
    totals=T.sum(0)
    assert np.all(totals>0)
    assert np.all(den[T>0]>0)
    a=np.divide(T,den,out=np.zeros_like(T),where=den>0)
    pred=C*(K.T@a)/totals[None,:]
    obs=T/totals[None,:]
    np.testing.assert_allclose(pred.sum(0),1,atol=1e-9)
    np.testing.assert_allclose(obs.sum(0),1,atol=1e-9)
    return obs,pred

def cell_features(v,ix,n,grid,bw):
    cnt=np.bincount(ix,minlength=n)
    assert np.all(cnt>0)
    mu=np.bincount(ix,weights=v,minlength=n)/cnt
    cdf=np.zeros((n,len(grid)))
    dens=np.zeros_like(cdf)
    # Continuous Gaussian kernels applied to each individual measured C*;
    # grid samples the resulting functions, not discretized trait outcomes.
    for j,a in enumerate(grid):
        z=(a-v)/bw
        cdf[:,j]=np.bincount(ix,weights=ndtr(z),minlength=n)/cnt
        dens[:,j]=np.bincount(ix,weights=np.exp(-.5*z*z)/(np.sqrt(2*np.pi)*bw),minlength=n)/cnt
    assert np.isfinite(cdf).all() and np.isfinite(dens).all()
    return mu,cdf,dens,cnt

def validate(x,g,cdf,mu,grid):
    losses=[]
    for b in np.unique(g):
        tr=g!=b;te=~tr
        K=kernel(x[te],x[tr])
        den=K.sum(1)
        support=(den>0)&(x[te]>=x[tr].min())&(x[te]<=x[tr].max())
        W=np.divide(K,den[:,None],out=np.zeros_like(K),where=den[:,None]>0)
        ess=np.divide(1.,np.sum(W*W,axis=1),out=np.zeros(len(W)),where=np.sum(W*W,axis=1)>0)
        support &= ess>=20
        if not support.any():continue
        W=W[support]
        y=cdf[te][support]
        p=W@cdf[tr]
        m0=cdf[tr].mean(0)
        # Integrated squared error on fixed continuous native C* grid.
        base=np.trapezoid((y-m0)**2,grid,axis=1)
        mod=np.trapezoid((y-p)**2,grid,axis=1)
        true_mu=mu[te][support]
        base_mu=(true_mu-mu[tr].mean())**2
        mod_mu=(true_mu-W@mu[tr])**2
        losses.append(dict(cells=int(support.sum()),total_cells=int(te.sum()),
            base_cdf=float(base.sum()),model_cdf=float(mod.sum()),
            base_mean=float(base_mu.sum()),model_mean=float(mod_mu.sum())))
    df=pd.DataFrame(losses)
    if df.empty:return dict(status="insufficient_support",tested_cells=0)
    return dict(status="estimated",tested_cells=int(df.cells.sum()),total_cells=len(x),
        tested_regions=len(df),total_regions=len(np.unique(g)),
        q2_cdf=float(1-df.model_cdf.sum()/df.base_cdf.sum()),
        q2_mean=float(1-df.model_mean.sum()/df.base_mean.sum()),
        improved_regions=int((df.model_cdf<df.base_cdf).sum()))

def aggregate(x,g,label,mu,cdf,dens,grid,median,q20,q80):
    # One common conditional response fitted to entire introduced range.
    # 0/1 target groups fixed by original PCA-env; -1 cells remain in training.
    K=kernel(x,x)
    ids,gi=np.unique(g,return_inverse=True)
    rng=np.random.default_rng(SEED)
    M=rng.multinomial(len(ids),np.full(len(ids),1/len(ids)),size=BOOT).T[gi].astype(float)
    good=((M*(label==0)[:,None]).sum(0)>0)&((M*(label==1)[:,None]).sum(0)>0)
    M=np.column_stack([np.ones(len(x)),M[:,good]])
    a,pa=transport_weights(K,label==0,M)
    b,pb=transport_weights(K,label==1,M)
    # first column = actual full data; remaining columns = regional bootstrap.
    def ci(v):return tuple(np.quantile(v[1:],[.025,.975])) if len(v)>1 else (np.nan,np.nan)
    def summary(name,obs,pred):
        res=obs-pred
        return dict(metric=name,observed=float(obs[0]),observed_lo=ci(obs)[0],observed_hi=ci(obs)[1],
            predicted=float(pred[0]),predicted_lo=ci(pred)[0],predicted_hi=ci(pred)[1],
            residual=float(res[0]),residual_lo=ci(res)[0],residual_hi=ci(res)[1])
    md=(b-a).T@mu;pd=(pb-pa).T@mu
    rows=[summary("mean_Cstar_novel_minus_analogous",md,pd)]
    delta=(b-a).T@cdf;pdelta=(pb-pa).T@cdf
    da=a.T@dens;db=b.T@dens;dpa=pa.T@dens;dpb=pb.T@dens
    assert np.min(np.stack([da,db,dpa,dpb]))>0
    logratio=np.log(db/da);plogratio=np.log(dpb/dpa)
    m=int(np.where(grid==median)[0][0]);lo=int(np.where(grid==q20)[0][0]);hi=int(np.where(grid==q80)[0][0])
    logratio-=logratio[:,m,None];plogratio-=plogratio[:,m,None]
    rows.append(summary("log_relative_frequency_q80_minus_q20",logratio[:,hi]-logratio[:,lo],plogratio[:,hi]-plogratio[:,lo]))
    rows.append(summary("cdf_difference_at_native_q20",delta[:,lo],pdelta[:,lo]))
    rows.append(summary("cdf_difference_at_native_q80",delta[:,hi],pdelta[:,hi]))
    norm=np.sqrt(np.trapezoid(delta[0]**2,grid))
    err=np.sqrt(np.trapezoid((delta[0]-pdelta[0])**2,grid))
    C=[]
    for j,z in enumerate(grid):
        r=dict(Cstar=float(z),observed_analogous_density=float(da[0,j]),
             observed_novel_density=float(db[0,j]),predicted_analogous_density=float(dpa[0,j]),
             predicted_novel_density=float(dpb[0,j]),observed_relative_ratio=float(np.exp(logratio[0,j])),
             predicted_relative_ratio=float(np.exp(plogratio[0,j])),
             observed_CDF_delta=float(delta[0,j]),predicted_CDF_delta=float(pdelta[0,j]))
        r["observed_ratio_lo"],r["observed_ratio_hi"]=np.exp(ci(logratio[:,j]))
        r["predicted_ratio_lo"],r["predicted_ratio_hi"]=np.exp(ci(plogratio[:,j]))
        C.append(r)
    W=K/K.sum(1)[:,None]
    ess=1/np.sum(W*W,axis=1)
    support=dict(bootstrap_retained=int(good.sum()),bootstrap_planned=BOOT,
        cdf_error_relative_to_no_redistribution=float(err/norm) if norm>0 else np.nan,
        bio15_analogous_mean=float(x[label==0].mean()),bio15_novel_mean=float(x[label==1].mean()),
        bio15_analogous_median=float(np.median(x[label==0])),bio15_novel_median=float(np.median(x[label==1])),
        analogous_cells=int((label==0).sum()),novel_cells=int((label==1).sum()),
        mixed_or_unclassified_training_cells=int((label<0).sum()),
        min_kernel_ESS_analogous=float(ess[label==0].min()),min_kernel_ESS_novel=float(ess[label==1].min()),
        novel_cells_kernel_ESS_ge20=int(np.sum((label==1)&(ess>=20))),
        analogous_cells_kernel_ESS_ge20=int(np.sum((label==0)&(ess>=20))))
    return rows,C,support

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    auth=w.authority_source((ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str},low_memory=False)
    assert len(wild)==297622
    wild["_cell"]=w.angular_cells(wild.latitude,wild.longitude)
    wild=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).copy()
    land=w.background_mesh(auth)
    wild,land,_=w.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=ROOT/"private/rasters")
    measured=w.load_three_axis(ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[c for c in measured if c!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    s=wild.loc[wild.taxon_name==SPECIES].dropna(subset=list(w.VARIABLES))
    sn=s.loc[s.range_state=="native"];si=s.loc[s.range_state=="introduced"]
    assert (len(sn),len(si))==(26161,49088)
    env,_=w._background_species_audit(auth,land.dropna(subset=list(w.VARIABLES)),SPECIES,land)
    transform,edges,nat,inv=w._pca_env_2d(env[env._range=="native"],env[env._range=="introduced"],sn,si,return_grid=True)
    frozen=json.loads(Path("analysis/v4/results/20261021_unified_abcde/S2_TWO_SPECIES_FULL_WCVP_NICHE_VERIFIED_20261021.json").read_text())
    assert abs(1-abs(nat-inv).sum()/2-frozen["species"][SPECIES]["PCA_env_background_corrected_Schoener_D"])<1e-5
    fn,fi=w.eligible(sn),w.eligible(si)
    n=w.make_cells(sn,True);full=w.make_cells(si,True)
    assert (len(n),len(full))==(1113,1139)
    nv,ni,nw=w.joint_records(fn,n,w.COLS,False)
    iv,ix,_=w.joint_records(fi,full,w.COLS,False)
    assert (len(nv),len(iv))==(13115,25532)
    k=w.NAMES.index("chroma");a=nv[:,k];v=iv[:,k]
    center=np.average(a,weights=nw)
    sd=float(np.sqrt(np.average((a-center)**2,weights=nw)))
    assert sd>0
    bw=TRAIT_BW_NATIVE_SD*sd
    q01,q05,q20,median,q80,q95,q99=weighted_quantile(a,nw,[.01,.05,.2,.5,.8,.95,.99])
    grid=np.unique(np.r_[np.linspace(q01,q99,121),q05,q20,median,q80,q95])
    assert len(grid)>100
    x=fi.groupby("cellkey")[AXIS].median().reindex(cellkeys(full)).to_numpy(float)
    g=full.block.to_numpy()
    assert len(np.unique(g))==34 and np.isfinite(x).all()
    ci,_,_=ac.classify(si,transform,edges,nat)
    assert tuple(ci.novel.value_counts().reindex([0.,1.]).to_numpy())==(931,190)
    positions=pd.Index(cellkeys(full)).get_indexer(cellkeys(ci))
    assert np.all(positions>=0) and len(np.unique(positions))==len(ci)
    label=np.full(len(full),-1,int);label[positions]=ci.novel.to_numpy(int)
    mu,cdf,dens,cnt=cell_features(v,ix,len(full),grid,bw)
    np.testing.assert_allclose(mu.mean(),32.2871888,atol=1e-6)
    np.testing.assert_allclose([mu[label==0].mean(),mu[label==1].mean()],[31.987781,33.653892],atol=2e-6)
    rows,curve,support=aggregate(x,g,label,mu,cdf,dens,grid,median,q20,q80)
    cv=validate(x,g,cdf,mu,grid)
    info=dict(species=SPECIES,training_cells=len(full),training_records=len(v),regions=len(np.unique(g)),
        climate_bandwidth=CLIMATE_BW,chroma_bandwidth=bw,native_q05=float(q05),native_q20=float(q20),native_median=float(median),
        native_q80=float(q80),native_q95=float(q95),**support,**{"cv_"+k:v for k,v in cv.items()})
    for name,df in (("summary",pd.DataFrame(rows)),("support",pd.DataFrame([info])),("curves",pd.DataFrame(curve))):
        df.to_csv(OUT/(name+".csv"),index=False)
        if name!="curves":print(name.upper()+"_BEGIN\n"+df.to_csv(index=False,float_format="%.9g")+name.upper()+"_END",flush=True)
    # Small fixed set of curve points for log inspection, not re-fitting.
    dd=pd.DataFrame(curve)
    print("CURVE_POINTS_BEGIN\n"+dd.loc[dd.Cstar.isin([q05,q20,median,q80,q95])].to_csv(index=False,float_format="%.9g")+"CURVE_POINTS_END",flush=True)
    (OUT/"design.json").write_text(json.dumps(dict(status="exploratory_post_result",training="all 1139 introduced cells",
        predictor="BIO15 only, fixed Gaussian bandwidth 10",response="continuous C* density, Gaussian bandwidth .25 native SD",
        target="fixed original unpaired analogous 931 vs novel 190 cells",validation="leave-one-20-degree-region-out, climate-only conditional CDF vs pooled CDF",
        uncertainty="499 regional resamples of common conditional distribution and target climate distributions",
        ratio="marginal density ratio normalized at native median; not previous matched multivariate model",
        no_pairs=True,no_outcome_bins=True,no_causal_inference=True),indent=2)+"\n")
    print("PASS all-cell continuous seasonality transport, fixed cohort and climate classification",flush=True)

if __name__=="__main__":main()
