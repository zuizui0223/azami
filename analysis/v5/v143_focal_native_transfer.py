"""Species-specific native climate associations transferred without refitting.
Exact V14.3 Part II cohort; original C* cell medians and low-tail response.
Aggregate diagnostics only; no private row/coordinate export.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from analysis.v5.novel_head_overlap import T
from analysis.v5.v143_dryseason_bridge_part2 import r,n,aligned_core,make_joint_cells,EXPECT

OUT=r.ROOT/"focal_native_transfer"
FIELDS=("chelsa_bio12","chelsa_bio01","chelsa_rsds_mean","chelsa_bio04","chelsa_bio15")
SCALE=np.array([500.,1.,1.,1.,20.])
ENDPOINTS=("cell_median_chroma","low_chroma_pp")
MODELS={"intercept":np.array([],int),"without_bio15":np.arange(4),"five_climate":np.arange(5)}
B=1999
MIN_TRAIN=100
MIN_TEST=8
MIN_REGIONS=8

def prep_focal():
    auth=r.authority_source((r.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(r.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str},low_memory=False)
    assert len(wild)==297622
    wild["_cell"]=r.angular_cells(wild.latitude,wild.longitude)
    wild=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).copy()
    land=r.background_mesh(auth)
    wild,land,_=r.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=r.ROOT/"private/rasters")
    measured=r.load_three_axis(r.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[c for c in measured if c!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    wild=wild.dropna(subset=list(r.AXES)).copy();assert len(wild)==144178
    old=pd.read_csv("manuscripts/v5_two_part_20261126/part2_direct_marginal_20261201.csv")
    for sp,f in wild.groupby("taxon_name"):
        sn,si=[f[f.range_state==key] for key in r.RANGES]
        env,_=n._background_species_audit(auth,land.dropna(subset=list(n.VARIABLES)),sp,land)
        native=make_joint_cells(sn);full=make_joint_cells(si);c=aligned_core(sn,si,env)
        ex=EXPECT[sp]
        assert (len(native),len(full))==ex[:2]
        assert int((c.novel==1).sum())==(30 if sp.endswith("arvense") else 190)
        matches=n.match_cells(c);l=np.concatenate([a for a,b in matches]);u=np.concatenate([b for a,b in matches])
        assert (len(l),len(matches))==ex[2:4]
        nv,ni,nw=n.joint_records(n.eligible(sn),native,n.COLS,False)
        iv,ii,_=n.joint_records(n.eligible(si),c,n.COLS,False)
        cuts,lo,hi=n.native_cuts(nv,nw)
        nc,ok=n.rank_codes(nv,cuts,lo,hi);assert ok.all()
        support=np.bincount(nc,minlength=n.K)>0;assert support.sum()==125
        nh,_,nk=n.cell_hist(nv,ni,len(native),cuts,lo,hi,support)
        ih,_,kept=n.cell_hist(iv,ii,len(c),cuts,lo,hi,support)
        assert np.all(nk>0) and (kept[l].sum(),kept[u].sum())==ex[4:]
        j=n.NAMES.index("chroma");mask=((np.arange(n.K)//(5**(2-j)))%5)==0
        a=ih[l][:,mask].sum(1);b=ih[u][:,mask].sum(1)
        row=old[(old.species==sp)&(old.contrast=="novel_low_chroma")]
        assert len(row)==1
        np.testing.assert_allclose([a.mean(),b.mean(),(b-a).mean()],row[["reference","comparison","difference"]].iloc[0].to_numpy(float),rtol=1e-8,atol=1e-10)
        native_x=native[list(FIELDS)].to_numpy(float)/SCALE
        nx=nh[:,mask].sum(1)*100.
        x0=c.iloc[l][list(FIELDS)].to_numpy(float)/SCALE
        x1=c.iloc[u][list(FIELDS)].to_numpy(float)/SCALE
        np.testing.assert_array_equal(c.iloc[l].block.to_numpy(),c.iloc[u].block.to_numpy())
        # Native and classified introduced cell medians use the Part I chroma statistic.
        # Low-tail response is exactly the frozen R4 joint-bin fraction.
        yc=np.column_stack([native[T[1]].to_numpy(float),nx])
        yi=np.column_stack([c[T[1]].to_numpy(float),ih[:,mask].sum(1)*100.])
        assert np.isfinite(yc).all() and np.isfinite(yi[np.r_[l,u]]).all()
        yield sp,native_x,yc,native.block.to_numpy(),c[list(FIELDS)].to_numpy(float)/SCALE,yi,c.novel.to_numpy(),l,u,c.block.to_numpy()


def fit(x,y,ind):
    # intercept and physical-unit slopes. Standardize training columns only.
    if not len(ind):return np.vstack([y.mean(0),np.zeros((5,y.shape[1]))])
    a=x[:,ind];mu=a.mean(0);sd=a.std(0)
    if np.any(sd<=1e-12):raise ValueError("Degenerate native climate")
    z=np.column_stack([np.ones(len(x)),(a-mu)/sd])
    b,_,rank,sing=np.linalg.lstsq(z,y,rcond=None)
    if rank!=z.shape[1] or sing[0]/sing[-1]>1e5:raise ValueError("Ill-conditioned native model")
    coef=np.zeros((6,y.shape[1]));coef[1+ind]=b[1:]/sd[:,None];coef[0]=b[0]-mu@coef[1+ind]
    return coef

def pred(x,b):return b[0]+x@b[1:]

def native_cv(x,y,g,sp,rows):
    ids=np.unique(g);res={name:[] for name in MODELS};dist=[]
    for q in ids:
        te=g==q;tr=~te
        if te.sum()<MIN_TEST or tr.sum()<MIN_TRAIN:continue
        a,b=x[tr],x[te]
        sd=a.std(0);mu=a.mean(0)
        if np.any(sd<=0):raise ValueError("Native support scale")
        d,_=cKDTree((a-mu)/sd).query((b-mu)/sd,k=20)
        dist.extend(d.mean(1))
        for name,ind in MODELS.items():
            p=pred(b,fit(a,y[tr],ind));err=(y[te]-p)**2
            res[name].append((int(te.sum()),err.mean(0)))
    assert len(res["intercept"])>=MIN_REGIONS
    den=np.array([a for a,b in res["intercept"]],float)
    m0=np.stack([b for a,b in res["intercept"]])
    m4=np.stack([b for a,b in res["without_bio15"]])
    for name,v in res.items():
        err=np.stack([b for a,b in v])
        for j,endpoint in enumerate(ENDPOINTS):
            a=np.average(err[:,j],weights=den);b=err[:,j].mean()
            rows.append(dict(species=sp,endpoint=endpoint,model=name,
                native_cells=len(x),native_regions=len(ids),evaluated_cells=int(den.sum()),evaluated_regions=len(den),
                mse_cell_equal=a,mse_region_equal=b,
                skill_cell_equal=1-a/np.average(m0[:,j],weights=den),
                skill_region_equal=1-b/m0[:,j].mean(),
                delta_mse_vs_without_bio15_cell_equal=np.average(m4[:,j],weights=den)-a,
                delta_mse_vs_without_bio15_region_equal=m4[:,j].mean()-b,
                positive_regions=int(np.sum(err[:,j]<m0[:,j]))))
    return float(np.quantile(dist,.95))

def model_boot(x,y,g):
    ids=np.unique(g);ix=[np.flatnonzero(g==q) for q in ids]
    draws=np.random.default_rng(20261205).integers(0,len(ids),size=(B,len(ids)))
    models={}
    for name,ind in MODELS.items():
        b=[fit(x,y,ind)]
        for draw in draws:
            k=np.concatenate([ix[j] for j in draw])
            try:b.append(fit(x[k],y[k],ind))
            except ValueError:b.append(np.full((6,2),np.nan))
        models[name]=np.stack(b)
    return models

def interval(v):
    z=v[np.isfinite(v)]
    if len(z)<int(.95*B):return [np.nan,np.nan,np.nan,np.nan]
    return np.quantile(z,[.00625,.025,.975,.99375])

def metrics(e,g):
    se=e**2
    return float(np.mean(se)),float(np.mean([se[g==q].mean() for q in np.unique(g)]))

def analyze(sp,x,y,g,xi,yi,novel,l,u,gi,coef,cv,transfer,groups,profiles):
    threshold=native_cv(x,y,g,sp,cv)
    models=model_boot(x,y,g)
    for name,b in models.items():
        for j,endpoint in enumerate(ENDPOINTS):
            for k,field in enumerate(("intercept",)+FIELDS):
                if k and k-1 not in MODELS[name]:continue
                q=interval(b[1:,k,j]);s=float(x[:,k-1].std()/y[:,j].std()) if k else np.nan
                coef.append(dict(species=sp,endpoint=endpoint,model=name,axis=field,
                    beta=float(b[0,k,j]),physical_unit=float(SCALE[k-1]) if k else 1.,
                    standardized_beta=float(b[0,k,j]*s),
                    pointwise_lo=q[1],pointwise_hi=q[2],bonferroni4_lo=q[0],bonferroni4_hi=q[3],
                    valid_bootstrap=int(np.isfinite(b[1:,k,j]).sum()),native_cells=len(x),native_regions=len(np.unique(g))))
    sd=x.std(0);mu=x.mean(0)
    d,_=cKDTree((x-mu)/sd).query((xi-mu)/sd,k=20)
    marginal=np.all((xi>=x.min(0))&(xi<=x.max(0)),axis=1)
    supported=marginal&(d.mean(1)<=threshold)
    assert np.array_equal(gi[l],gi[u])
    # Descriptive all-classified group profiles and direct out-of-range count.
    for name,b in models.items():
        pi=pred(xi,b[0])
        for label,mask in [("native",np.ones(len(x),bool)),("introduced_analogous",novel==0),("introduced_novel",novel==1)]:
            xx,yy,pp=(x,y,pred(x,b[0])) if label=="native" else (xi,yi,pi)
            for j,endpoint in enumerate(ENDPOINTS):
                good=mask&np.isfinite(yy[:,j])
                row=dict(species=sp,endpoint=endpoint,model=name,group=label,cells=int(good.sum()),
                    observed_mean=float(yy[good,j].mean()),predicted_mean=float(pp[good,j].mean()),
                    mse=float(np.mean((yy[good,j]-pp[good,j])**2)),
                    predictions_outside_0_100=int(np.sum((pp[good,j]<0)|(pp[good,j]>100))) if j==1 else 0)
                groups.append(row)
    for j,endpoint in enumerate(ENDPOINTS):
        for k,field in enumerate(FIELDS):
            profiles.append(dict(species=sp,endpoint=endpoint,axis=field,native_cells=len(x),
                pearson_r=float(np.corrcoef(x[:,k],y[:,j])[0,1])))
    for scope,keep in [("all_original_pairs",np.ones(len(l),bool)),("native_climate_supported",supported[l]&supported[u])]:
        a=l[keep];z=u[keep];g2=gi[a];ids=np.unique(g2)
        for name,b in models.items():
            for j,endpoint in enumerate(ENDPOINTS):
                row=dict(species=sp,endpoint=endpoint,model=name,scope=scope,
                    original_pairs=len(l),pairs=len(a),regions=len(ids),supported_pairs=int((supported[l]&supported[u]).sum()),
                    marginal_pairs=int((marginal[l]&marginal[u]).sum()),native_lobo_knn20_q95=threshold)
                if len(a)<25 or len(ids)<8:
                    row["status"]="insufficient_support";transfer.append(row);continue
                dx=xi[z]-xi[a];obs=yi[z,j]-yi[a,j]
                p=dx@b[0,1:,j];e=obs-p
                m0,m1=metrics(e,g2);z0,z1=metrics(obs,g2)
                without=dx@models["without_bio15"][0,1:,j];m4,m41=metrics(obs-without,g2)
                w=np.random.default_rng(20261206).multinomial(len(ids),np.full(len(ids),1/len(ids)),size=B)
                den=w@np.array([np.sum(g2==q) for q in ids])
                ob=(w@np.array([obs[g2==q].sum() for q in ids]))/den
                xbar=(w@np.stack([dx[g2==q].sum(0) for q in ids]))/den[:,None]
                pb=np.einsum("ij,ij->i",xbar,b[1:,1:,j])
                rb=ob-pb;bb=xbar[:,4]*b[1:,5,j]
                intervals=[interval(v) for v in (ob,pb,rb,bb)]
                term=dx[:,4]*b[0,5,j]
                row.update(status="estimated_descriptive",observed_difference=float(obs.mean()),
                    predicted_difference=float(p.mean()),residual_difference=float(e.mean()),
                    bio15_component=float(term.mean()),
                    observed_lo=intervals[0][1],observed_hi=intervals[0][2],
                    predicted_lo=intervals[1][1],predicted_hi=intervals[1][2],
                    residual_lo=intervals[2][1],residual_hi=intervals[2][2],
                    bio15_lo=intervals[3][1],bio15_hi=intervals[3][2],
                    mse_pair_equal=m0,mse_region_equal=m1,skill_pair_equal=1-m0/z0,skill_region_equal=1-m1/z1,
                    delta_mse_vs_without_bio15_pair_equal=m4-m0,delta_mse_vs_without_bio15_region_equal=m41-m1)
                transfer.append(row)

def synthetic():
    assert T[1]=="corolla_lab_chroma_median"
    # Exercise the complete downstream pipeline on synthetic cells, not only fit().
    x=np.random.default_rng(10).normal(size=(100,5))
    b=np.arange(12,dtype=float).reshape(6,2)
    y=pred(x,b)
    np.testing.assert_allclose(fit(x,y,np.arange(5)),b,atol=1e-10)
    np.testing.assert_allclose(pred(x,fit(x,y,np.arange(5))),y,atol=1e-10)
    np.testing.assert_allclose(fit(x,y,np.array([],int))[0],y.mean(0))
    rng=np.random.default_rng(17)
    xx=rng.normal(size=(180,5));gg=np.repeat(np.arange(12),15)
    yy=np.column_stack([30+xx[:,4],20-2*xx[:,4]])+rng.normal(size=(180,2))
    # Four cells per introduced block, two analogous and two novel.
    ix=np.arange(48);gi=np.repeat(np.arange(12),4);nn=np.tile([0,0,1,1],12)
    left=ix[nn==0];right=ix[nn==1];xi=xx[ix].copy();yi=yy[ix].copy()
    # Use 3 pairs per block to pass the 25-pair gate.
    xi=xx[:72].copy();yi=yy[:72].copy();gi=np.repeat(np.arange(12),6)
    nn=np.tile([0,0,0,1,1,1],12);left=np.flatnonzero(nn==0);right=np.flatnonzero(nn==1)
    a,c,t,g,p=[],[],[],[],[]
    analyze("synthetic",xx,yy,gg,xi,yi,nn,left,right,gi,a,c,t,g,p)
    assert (len(a),len(c),len(t),len(g),len(p))==(24,6,12,18,10)
    assert all(row["status"]=="estimated_descriptive" for row in t if row["scope"]=="all_original_pairs")
    assert all(row["valid_bootstrap"]>0 for row in a)
    print("Synthetic full transfer pipeline passed",flush=True)

def main():
    synthetic();OUT.mkdir(parents=True,exist_ok=True)
    coef=[];cv=[];transfer=[];groups=[];profiles=[]
    for sp,x,y,g,xi,yi,novel,l,u,gi in prep_focal():
        analyze(sp,x,y,g,xi,yi,novel,l,u,gi,coef,cv,transfer,groups,profiles)
        print("Completed species aggregate:",sp,flush=True)
    assert (len(coef),len(cv),len(transfer),len(groups),len(profiles))==(48,12,24,36,20)
    for name,data in [("native_coefficients",coef),("native_region_cv",cv),("introduced_pair_transfer",transfer),
                      ("range_profiles",groups),("native_correlations",profiles)]:
        pd.DataFrame(data).to_csv(OUT/(name+".csv"),index=False)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="FOCAL_NATIVE_TRANSFER_COMPLETE",
        original_r4_replayed=True,models_fitted_only_on_same_species_native=True,
        native_cells={"CA":1366,"CV":1113},original_pairs={"CA":30,"CV":146},
        bootstrap_draws=B,limits="fixed R4 native q20 outcome for CV; mixed geographic observation; diagnostic transfer, not independent confirmation or fitness"),indent=2)+"\n")
if __name__=="__main__":main()
