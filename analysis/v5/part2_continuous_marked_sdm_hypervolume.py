"""Native-only marked relative record-intensity SDM and model-based joint HDR.
Protected records, quadrature coordinates and simulated marks never leave runner.
"""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import logsumexp
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from scipy.stats import chi2
from analysis.v5 import part2_native_repertoire_breadth as B
from analysis.v5 import part2_climate_blind_spatial_atlas as A
from analysis.v5 import phenotype_probability_field as W

ROOT=B.ROOT
OUT=ROOT/"part2_continuous_marked_sdm_hypervolume"
SEED=20261210
RIDGE=.01
FLOOR=.0001
H=.5
CENTERS=1024
CAL=4096
PROP=8192
BOOT=399
TRAITS=B.TRAITS
CLIMATE=B.CLIMATE
DOMAINS=("native","introduced")

def norm(w):
    w=np.asarray(w,float)
    assert np.isfinite(w).all() and (w>=0).all() and w.sum()>0
    return w/w.sum()

def scale(x,w):
    w=norm(w);mu=w@x
    sd=np.sqrt(w@((x-mu)**2))
    assert (sd>1e-8).all() and np.isfinite(sd).all()
    return mu,sd

def basis(x):
    return np.column_stack([x,x*x])

def rw(f):
    return A.localweights(A.cellid(f.latitude,f.longitude,1),f.user_id.astype(str).to_numpy())

def load(sp):
    G=B.G; L=B.A
    auth=G.authority_source((ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild["_cell"]=G.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=G.background_mesh(auth)
    f=wild.loc[wild.taxon_name==sp].copy()
    f,land,_=G.apply_original_five_CHELSA(f,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=ROOT/"private/rasters")
    m=L.load_three_axis(ROOT/"private/original-measured.csv.gz")
    f=f.drop(columns=[k for k in m if k!="obs_id"],errors="ignore").merge(m,on="obs_id",how="left",validate="one_to_one")
    f=f.sort_values("obs_id",kind="stable")
    env,_=G._background_species_audit(auth,land.dropna(subset=CLIMATE),sp,land)
    en=env[env._range=="native"];ei=env[env._range=="introduced"]
    cf=f.dropna(subset=CLIMATE).copy().reset_index(drop=True)
    assert np.isfinite(cf[CLIMATE].to_numpy(float)).all()
    sn0,si0=[cf[cf.range_state==k] for k in DOMAINS]
    rn,ri=[cf[(cf.range_state==k)&cf.obs_id.isin(ref_ids)] for k in DOMAINS]
    tr,edges,oldnat,oldinv=G._pca_env_2d(en,ei,rn,ri,return_grid=True)
    np.testing.assert_allclose(1-abs(oldnat-oldinv).sum()/2,B.F.OLD_D[sp],atol=1e-5)
    nat,inv=B.F.raw_pca(tr,edges,en,ei,sn0,si0)["records"]
    sn,si=[B.R.eligible(f[f.range_state==k]) for k in DOMAINS]
    assert (len(sn),len(si))==B.F.COUNTS[sp]
    lab=B.F.labels(si,tr,edges,nat,inv,"core95")
    assert tuple(int((lab==k).sum()) for k in (0,1,-1))==B.P.EXPECTED[sp]
    for q in (sn,si):
        np.testing.assert_allclose(q[G.T].to_numpy(float),q[B.R.cols()].to_numpy(float)[:,[1,0,2]],rtol=0,atol=1e-10)
    marks=pd.concat([sn,si],ignore_index=True)
    assert marks.obs_id.is_unique and marks.obs_id.isin(cf.obs_id).all()
    return cf,marks,env.reset_index(drop=True)

def fit_sdm(x,wx,bg,wb):
    """Area-quadrature profile log likelihood, fixed ridge on slopes."""
    a,b=basis(x),basis(bg);wx,wb=norm(wx),norm(wb)
    mean=wx@a;logw=np.log(wb)
    def fun(t):
        lp=b@t+logw;lz=logsumexp(lp)
        return float(lz-mean@t+.5*RIDGE*(t@t)),b.T@np.exp(lp-lz)-mean+RIDGE*t
    res=minimize(fun,np.zeros(a.shape[1]),jac=True,method="L-BFGS-B",options={"maxiter":1500,"ftol":1e-13,"gtol":1e-7})
    loss,grad=fun(res.x)
    gap=float(grad@grad/(2*RIDGE))
    if not np.isfinite(loss) or not np.isfinite(res.x).all() or gap>1e-6:
        raise RuntimeError("SDM objective certificate failed")
    return res.x,gap

def sdm_gain(beta,x,w,bg,bw):
    return float(norm(w)@(basis(x)@beta)-logsumexp(basis(bg)@beta+np.log(norm(bw))))

def fit_mark(x,y,w,climate):
    """Weighted multivariate ridge, shared full residual covariance."""
    d=np.column_stack([np.ones(len(x)),basis(x)]) if climate else np.ones((len(x),1))
    w=norm(w);pen=np.diag([0]+[RIDGE]*(d.shape[1]-1))
    coef=np.linalg.solve(d.T@(w[:,None]*d)+pen,d.T@(w[:,None]*y))
    r=y-d@coef
    cov=r.T@(w[:,None]*r)+FLOOR*np.eye(y.shape[1])
    return coef,np.linalg.cholesky(cov)

def mean_mark(fit,x):
    coef,_=fit
    d=np.column_stack([np.ones(len(x)),basis(x)]) if len(coef)>1 else np.ones((len(x),1))
    return d@coef

def score_mark(fit,x,y):
    mu=mean_mark(fit,x);L=fit[1]
    r=y-mu;d2=np.sum(np.linalg.solve(L,r.T).T**2,axis=1)
    lp=-.5*(y.shape[1]*np.log(2*np.pi)+2*np.log(np.diag(L)).sum()+d2)
    return np.column_stack([lp,np.mean(r*r,axis=1),(d2<=chi2.ppf(.95,y.shape[1])).astype(float)])

def draw_mark(fit,x,rng):
    return mean_mark(fit,x)+rng.normal(size=(len(x),fit[1].shape[0]))@fit[1].T

def systematic(w,n,rng):
    c=np.cumsum(norm(w));c[-1]=1.
    return np.searchsorted(c,(np.arange(n)+rng.random())/n,side="right")

def sample_kde(x,n,rng):
    return x[rng.integers(len(x),size=n)]+H*rng.normal(size=(n,x.shape[1]))

def kde_lp(q,x):
    out=np.empty(len(q));const=np.log(len(x))+x.shape[1]*np.log(H*np.sqrt(2*np.pi))
    for j in range(0,len(q),256):
        z=-cdist(q[j:j+256],x,"sqeuclidean")/(2*H**2)
        out[j:j+256]=logsumexp(z,axis=1)-const
    return out

def ess(w):
    w=np.asarray(w,float);den=w@w
    return float(w.sum()**2/den) if den>0 else 0.

def compare_hdr(a,b,rng,cal=CAL,prop=PROP):
    """Independent density cutoffs and balance-heuristic importance integral."""
    assert a.shape[1]==b.shape[1] and prop%2==0
    qa,qb=sample_kde(a,cal,rng),sample_kde(b,cal,rng)
    ca,cb=np.quantile(kde_lp(qa,a),.05),np.quantile(kde_lp(qb,b),.05)
    q=np.vstack([sample_kde(a,prop//2,rng),sample_kde(b,prop//2,rng)])
    la,lb=kde_lp(q,a),kde_lp(q,b);lm=np.logaddexp(la,lb)-np.log(2)
    ia,ib=la>=ca,lb>=cb
    inv=np.exp(-lm)
    wa,wb,wi,wu=[inv*v for v in (ia,ib,ia&ib,ia|ib)]
    va,vb,vi,vu=[v.mean() for v in (wa,wb,wi,wu)]
    assert np.isfinite([va,vb,vi,vu]).all() and va>0 and vb>0 and vu>0
    np.testing.assert_allclose(va+vb-vi,vu,rtol=1e-10)
    pa,pb=np.exp(la-lm),np.exp(lb-lm)
    return dict(reference_volume=float(va),comparison_volume=float(vb),intersection_volume=float(vi),
        jaccard=float(vi/vu),density_overlap=float(np.minimum(pa,pb).mean()),
        comparison_mass_outside_reference=float((pb*~ia).sum()/pb.sum()),
        reference_mass_outside_comparison=float((pa*~ib).sum()/pa.sum()),
        reference_hdr_mass=float((pa*ia).sum()/pa.sum()),comparison_hdr_mass=float((pb*ib).sum()/pb.sum()),
        reference_mc_mass=float(pa.mean()),comparison_mc_mass=float(pb.mean()),
        reference_volume_ess=ess(wa),comparison_volume_ess=ess(wb),intersection_ess=ess(wi),union_ess=ess(wu))

def gate(f,bg):
    return len(f)>=20 and f.user_id.nunique()>=8 and len(np.unique(A.cellid(f.latitude,f.longitude,1)))>=3 and len(bg)>=20

def blockweights(f,bl):
    w=np.zeros(len(f));ids=np.unique(bl)
    for k in ids:
        ix=np.flatnonzero(bl==k);w[ix]=rw(f.iloc[ix])/len(ids)
    return norm(w)

def aggregate_scores(rows):
    result=[]
    d=pd.DataFrame(rows)
    if d.empty:return result
    for (sp,rg,kind,metric),g in d.groupby(["species","range","kind","metric"]):
        v=g.groupby("block").value.mean().to_numpy()
        n=len(v);m=float(v.mean()) if n>=3 else None
        lo=hi=None
        if n>=8:
            rng=np.random.default_rng(SEED);z=v[rng.integers(n,size=(BOOT,n))].mean(1)
            lo,hi=map(float,np.quantile(z,[.025,.975]))
        result.append(dict(species=sp,range=rg,kind=kind,metric=metric,blocks=n,half_blocks=len(g),
                           estimate=m,lo=lo,hi=hi,status="conditional_block_interval" if n>=8 else "descriptive" if n>=3 else "insufficient"))
    return result

def evaluate(sp,occ,marks,bg):
    ob=B.R.block(occ);mb=B.R.block(marks);bb=B.R.block(bg)
    folds=W.folds(occ[["latitude","longitude"]].to_numpy(float))
    mapping={int(k):int(folds[ob==k][0]) for k in np.unique(ob)}
    assert all(len(np.unique(folds[ob==k]))==1 for k in mapping)
    mf=np.array([mapping[int(k)] for k in mb]);bf=np.array([mapping.get(int(k),-1) for k in bb])
    oh=B.E.obs_fold(occ.user_id.astype(str).to_numpy());mh=B.E.obs_fold(marks.user_id.astype(str).to_numpy())
    org=occ.range_state.to_numpy();mrg=marks.range_state.to_numpy();brg=bg._range.to_numpy()
    O=occ[CLIMATE].to_numpy(float);X=marks[CLIMATE].to_numpy(float);Y=marks[TRAITS].to_numpy(float);Q=bg[CLIMATE].to_numpy(float)
    bw=bg._area_weight.to_numpy(float)
    scores=[];hvs=[];support=[];fitdiag=[]
    for k in range(W.NFOLD):
        for half in (0,1):
            ot=(org=="native")&(folds!=k)&(oh!=half)
            mt=(mrg=="native")&(mf!=k)&(mh!=half)
            bt=(brg=="native")&(bf!=k)
            if min(ot.sum(),mt.sum(),bt.sum())<100:raise ValueError("insufficient native training")
            cm,cs=scale(Q[bt],bw[bt]);tm,ts=scale(Y[mt],rw(marks.loc[mt]))
            oz=(O-cm)/cs;xz=(X-cm)/cs;qz=(Q-cm)/cs;yz=(Y-tm)/ts
            b0,g0=fit_sdm(oz[ot],rw(occ.loc[ot]),qz[bt],bw[bt])
            b1,g1=fit_sdm(xz[mt],rw(marks.loc[mt]),qz[bt],bw[bt])
            fit0=fit_mark(xz[mt],yz[mt],rw(marks.loc[mt]),False)
            fit1=fit_mark(xz[mt],yz[mt],rw(marks.loc[mt]),True)
            tree=cKDTree(qz[bt]);nn=tree.query(qz[bt],k=2)[0][:,1];cut=float(np.quantile(nn,.95))
            lower,upper=qz[bt].min(0),qz[bt].max(0)
            fitdiag.append(dict(species=sp,fold=k,half=half,native_all=int(ot.sum()),native_marks=int(mt.sum()),native_background=int(bt.sum()),
                                all_objective_gap=g0,marked_objective_gap=g1,background_nn95=cut))
            for r in DOMAINS:
                oi=np.flatnonzero((org==r)&(folds==k)&(oh==half))
                mi=np.flatnonzero((mrg==r)&(mf==k)&(mh==half))
                assert not set(occ.iloc[oi].user_id)&set(occ.loc[ot].user_id)
                assert not set(marks.iloc[mi].user_id)&set(marks.loc[mt].user_id)
                assert not set(ob[oi])&set(ob[ot]) and not set(mb[mi])&set(mb[mt])
                common=[];nall=0;nmark=0;mtarget=[];btarget=[]
                def add(block,kind,metric,value):
                    scores.append(dict(species=sp,range=r,kind=kind,metric=metric,block=int(block),value=float(value)))
                for block in np.union1d(ob[oi],mb[mi]):
                    a=oi[ob[oi]==block];m=mi[mb[mi]==block]
                    b=np.flatnonzero((brg==r)&(bb==block))
                    oka=gate(occ.iloc[a],bg.iloc[b]);okm=gate(marks.iloc[m],bg.iloc[b])
                    if oka:
                        nall+=len(a)
                        add(block,"all_records","sdm_log_gain",sdm_gain(b0,oz[a],rw(occ.iloc[a]),qz[b],bw[b]))
                    if okm:
                        nmark+=len(m)
                        add(block,"marked_records","sdm_log_gain",sdm_gain(b1,xz[m],rw(marks.iloc[m]),qz[b],bw[b]))
                        w=rw(marks.iloc[m]);s0=w@score_mark(fit0,xz[m],yz[m]);s1=w@score_mark(fit1,xz[m],yz[m])
                        for j,name in enumerate(("log_density","mse","coverage95")):
                            add(block,"marks_constant",name,s0[j]);add(block,"marks_climate",name,s1[j])
                        add(block,"marks_comparison","log_density_gain",s1[0]-s0[0])
                        add(block,"marks_comparison","mse_gain",s0[1]-s1[1])
                        d=tree.query(xz[m],k=1)[0];axis=((xz[m]<lower)|(xz[m]>upper)).any(1)
                        add(block,"support","nn_extrapolation_fraction",w@(d>cut))
                        add(block,"support","axis_extrapolation_fraction",w@axis)
                    if oka and okm:
                        common.append(int(block));mtarget.append(m);btarget.append(b)
                support.append(dict(species=sp,range=r,fold=k,half=half,all_target=len(oi),all_supported=nall,
                    marked_target=len(mi),marked_supported=nmark,joint_blocks=len(common),
                    joint_records=sum(map(len,mtarget)),joint_background=sum(map(len,btarget))))
                if not common:continue
                # All three joint distributions share precisely the same blocks.
                ii=np.concatenate(mtarget);jj=np.concatenate(btarget)
                tw=blockweights(marks.iloc[ii],mb[ii])
                sw=np.concatenate([np.exp(basis(qz[b])@b1+np.log(bw[b])-logsumexp(basis(qz[b])@b1+np.log(bw[b])))/len(common) for b in btarget])
                np.testing.assert_allclose(sw.sum(),1,atol=1e-10)
                ni=np.flatnonzero(mt);nw=blockweights(marks.iloc[ni],mb[ni])
                for rep in (0,1):
                    rng=np.random.default_rng(np.random.SeedSequence([SEED,k,half,DOMAINS.index(r),rep]))
                    ix=ii[systematic(tw,CENTERS,rng)];qx=jj[systematic(sw,CENTERS,rng)]
                    nref=ni[systematic(nw,CENTERS,rng)]
                    observed=np.column_stack([xz[ix],yz[ix]])
                    conditional=np.column_stack([xz[ix],draw_mark(fit1,xz[ix],rng)])
                    full=np.column_stack([qz[qx],draw_mark(fit1,qz[qx],rng)])
                    reference=np.column_stack([xz[nref],yz[nref]])
                    for label,z in (("conditional",conditional),("full",full)):
                        raw=z[:,5:]*ts+tm
                        impossible=(raw[:,0]<0)|(raw[:,0]>180)|(raw[:,1]<0)|(raw[:,2]<=0)
                        # Source trait order is G.T, validated above (angle, chroma, outline).
                        fitdiag.append(dict(species=sp,fold=k,half=half,range=r,forecast=label,rep=rep,
                            impossible_mark_fraction=float(impossible.mean())))
                    comparisons=[("conditional_vs_observed",conditional,observed),("full_vs_observed",full,observed)]
                    if r=="introduced":comparisons.append(("native_reference_vs_observed",reference,observed))
                    for name,a,b in comparisons:
                        for space,sl in (("climate",slice(0,5)),("trait",slice(5,8)),("joint",slice(0,8))):
                            z=compare_hdr(a[:,sl],b[:,sl],rng)
                            hvs.append(dict(species=sp,range=r,fold=k,half=half,rep=rep,comparison=name,space=space,
                                blocks=len(common),records=len(ii),**z))
                print(sp,r,k,half,"supported joint blocks",len(common),flush=True)
    # Do not export block IDs; only paired aggregate score intervals.
    d=pd.DataFrame(hvs)
    if not d.empty:
        keys=["species","range","fold","half","comparison","space"]
        for col in ("reference_volume","comparison_volume","intersection_volume","jaccard","density_overlap"):
            g=d.groupby(keys)[col]
            spread=g.transform("max")-g.transform("min")
            d[col+"_rep_relative_difference"]=spread/np.maximum(g.transform("mean"),1e-12)
        d["mc_status"]=np.where((d.reference_volume_ess>=100)&(d.comparison_volume_ess>=100)&(d.union_ess>=100)&
            (d.reference_volume_rep_relative_difference<=.2)&(d.comparison_volume_rep_relative_difference<=.2)&
            (d.jaccard_rep_relative_difference<=.2)&(d.density_overlap_rep_relative_difference<=.2)&
            (abs(d.reference_hdr_mass-.95)<=.03)&(abs(d.comparison_hdr_mass-.95)<=.03),
            "pilot_mc_stable","mc_unstable")
    return aggregate_scores(scores),d,support,fitdiag

def self_test():
    rng=np.random.default_rng(7);x=rng.normal(size=(2500,5));w=np.ones(len(x))
    b,g=fit_sdm(x,w,x,w);np.testing.assert_allclose(b,0,atol=1e-8);assert abs(sdm_gain(b,x,w,x,w))<1e-10
    # A known climate-dependent marked process must improve proper scoring.
    y=x[:,:3]+rng.normal(size=(len(x),3))*.3
    f0=fit_mark(x[:1800],y[:1800],w[:1800],False);f1=fit_mark(x[:1800],y[:1800],w[:1800],True)
    a=score_mark(f0,x[1800:],y[1800:]);b=score_mark(f1,x[1800:],y[1800:])
    assert (b[:,0]-a[:,0]).mean()>1 and b[:,1].mean()<a[:,1].mean()
    # Constant mark null should not show a strong spurious predictive gain.
    y=rng.normal(size=(len(x),3));f0=fit_mark(x[:1800],y[:1800],w[:1800],False);f1=fit_mark(x[:1800],y[:1800],w[:1800],True)
    assert (score_mark(f1,x[1800:],y[1800:])[:,0]-score_mark(f0,x[1800:],y[1800:])[:,0]).mean()<.1
    q=rng.normal(size=(256,3));v=compare_hdr(q,q,rng,cal=4096,prop=8192)
    np.testing.assert_allclose(v["density_overlap"],1,atol=1e-10)
    assert v["jaccard"]>.9 and abs(v["reference_hdr_mass"]-.95)<.025
    v=compare_hdr(q,q+5,rng,cal=1024,prop=2048);assert v["density_overlap"]<.01
    z=systematic([0,1,0],100,rng);assert (z==1).all()
    print("synthetic normalization, null, known signal and HDR checks passed")

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--self-test",action="store_true");ap.add_argument("--species",choices=["arvense","vulgare"])
    args=ap.parse_args()
    if args.self_test:self_test();return
    if not args.species:ap.error("--species required")
    sp="Cirsium "+args.species;occ,marks,bg=load(sp)
    scores,hv,support,fitdiag=evaluate(sp,occ,marks,bg)
    OUT.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(scores).to_csv(OUT/"scores.csv",index=False)
    hv.to_csv(OUT/"hypervolume.csv",index=False)
    pd.DataFrame(support).to_csv(OUT/"support.csv",index=False)
    pd.DataFrame(fitdiag).to_csv(OUT/"fit_diagnostics.csv",index=False)
    summary=dict(species=sp,source={r:dict(all_climate_complete=int((occ.range_state==r).sum()),
        marked=int((marks.range_state==r).sum()),background_points=int((bg._range==r).sum())) for r in DOMAINS},
        score_rows=len(scores),hypervolume_rows=len(hv),support_rows=len(support),
        mc_stable_rows=int((hv.mc_status=="pilot_mc_stable").sum()) if not hv.empty else 0,
        interpretation="relative record intensity and observed phenotype distribution, not calibrated occupancy or adaptation")
    (OUT/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary),flush=True)
if __name__=="__main__":main()
