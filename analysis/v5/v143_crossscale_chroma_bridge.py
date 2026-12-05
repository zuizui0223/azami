"""One fixed cross-scale transfer diagnostic: train on native nonfocal taxa,
predict low-chroma frequency differences in the two held-out species.
Aggregate-only output. Original climate labels and R4 pairs are unchanged.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from analysis.v4.s1_climate_trait_hypervolume import geo_aggregate,standardise_cells,PHENOTYPE
from analysis.v4 import s1_h3_climate_analogue_alignment as h
from analysis.v5.v143_supervisor_monthly_rain import recover_native,EXPECTED as PART1_EXPECT
from analysis.v5.v143_dryseason_bridge_part2 import r,n,aligned_core,make_joint_cells,EXPECT
from analysis.v5.native_pca_env import SPECIES_KEYS
from analysis.v5.phenotype_redistribution import weighted_quantile

OUT=r.ROOT/"crossscale_chroma_bridge"
FIELDS=("chelsa_bio12","chelsa_bio01","chelsa_rsds_mean","chelsa_bio04","chelsa_bio15")
SCALE=np.array([500.,1.,1.,1.,20.])
EXTRA=FIELDS[3:]
B=999
MODELS={"no_bio15":np.arange(4),"with_bio15":np.arange(5)}
FOCAL=set(SPECIES_KEYS.values())

def solve(xx,xy):
    # physical units; condition checks on correlation-scale matrix
    sd=np.sqrt(np.diagonal(xx,axis1=-2,axis2=-1))
    if np.any(~np.isfinite(sd)) or np.any(sd<=1e-12):raise ValueError("Degenerate predictor")
    z=xx/sd[...,None]/sd[...,None,:]
    if np.any(np.linalg.cond(z)>1e6):raise ValueError("Ill-conditioned frozen model")
    return np.linalg.solve(z,(xy/sd)[...,None])[...,0]/sd

def macro(frame,grain):
    # Original eligible cell/record gate before focal exclusion; no change to original Part I.
    original,_=geo_aggregate(frame,grain,EXTRA)
    assert (original.accepted_key.nunique(),len(original),int(original.n_photos.sum()))==PART1_EXPECT[grain]
    keys=["accepted_key","_latcell","_loncell"]
    train=frame.loc[~frame.accepted_key.astype(str).isin(FOCAL)].copy()
    train["_latcell"]=np.floor((train.latitude+90)/grain).astype(int)
    train["_loncell"]=np.floor((train.longitude+180)/grain).astype(int)
    cells,_=geo_aggregate(train,grain,EXTRA)
    assert not cells.accepted_key.astype(str).isin(FOCAL).any()
    train=train.merge(cells[keys+["n_photos"]],on=keys,how="inner",validate="many_to_one")
    assert len(train)==int(cells.n_photos.sum())
    # Strict below the cell-equal native q20, as original right-sided quintile coding.
    train["low"]=0.
    for _,g in train.groupby("accepted_key"):
        cut=weighted_quantile(g[PHENOTYPE[1]].to_numpy(float),1/g.n_photos.to_numpy(float),[.2])[0]
        train.loc[g.index,"low"]=(g[PHENOTYPE[1]].to_numpy(float)<cut)*100.
    tail=train.groupby(keys,sort=True).low.mean().rename("low").reset_index()
    cells=cells.merge(tail,on=keys,validate="one_to_one",sort=False)
    cells=cells.sort_values(keys).reset_index(drop=True)
    z,_=standardise_cells(cells,EXTRA)
    taxa=h.eligible_taxa(z)
    for t,(key,g) in zip(taxa,z.groupby("accepted_key",sort=True),strict=True):
        assert t["taxon"]==str(key)
        t["x"]=np.column_stack([t["x"],g[["_z6","_z7"]].to_numpy()])
        t["raw"]=g[list(FIELDS)].to_numpy(float)/SCALE
        t["low"]=g.low.to_numpy(float)
    k=len(taxa)
    assert k>=25
    rng=np.random.default_rng(20261109)
    multi=np.vstack([np.ones(k),np.random.default_rng(20261205).multinomial(k,np.full(k,1/k),size=B)])
    xx=[];xy=[];counts=[]
    for rep in range(24):
        picks=[rng.choice(len(t["x"]),8,replace=False) for t in taxa]
        x=np.stack([t["x"][p] for t,p in zip(taxa,picks)])
        y=np.stack([t["y"][p] for t,p in zip(taxa,picks)])
        sector=np.array([t["sector"] for t in taxa])
        pair,meta=h.matched_pairs(x,y,sector,h.CLIMATE_ANALOG_Z*np.sqrt(5/3))
        if meta["status"]!="qualified":continue
        i,j=pair["i"],pair["j"];counts.append(len(i))
        a=np.stack([t["raw"][p] for t,p in zip(taxa,picks)])
        v=np.stack([t["low"][p] for t,p in zip(taxa,picks)])
        dx=(a[i,:,None,:]-a[j,None,:,:]).reshape(len(i),64,5)
        dy=(v[i,:,None]-v[j,None,:]).reshape(len(i),64)
        dx-=dx.mean(1,keepdims=True);dy-=dy.mean(1,keepdims=True)
        w=multi[:,i]*multi[:,j];den=w.sum(1,keepdims=True)
        if np.any(den<=0):raise ValueError("Bootstrap lacks pair support")
        w=w/den
        xx.append((w@((np.einsum("nka,nkb->nab",dx,dx)/64).reshape(len(i),25))).reshape(-1,5,5))
        xy.append(w@(np.einsum("nka,nk->na",dx,dy)/64))
    assert len(counts)>=12
    xx=np.mean(xx,0);xy=np.mean(xy,0)
    models={};rows=[]
    for name,ind in MODELS.items():
        b=solve(xx[:,ind][:,:,ind],xy[:,ind])
        bfull=np.zeros((B+1,5));bfull[:,ind]=b
        models[name]=bfull
        for f,j in zip(np.array(FIELDS)[ind],ind):
            vals=bfull[1:,j]
            q=np.quantile(vals,[.0125,.025,.975,.9875])
            rows.append(dict(grain=grain,model=name,axis=f,beta_pp=bfull[0,j],unit=SCALE[j],
                pointwise_lo=q[1],pointwise_hi=q[2],two_grain_lo=q[0],two_grain_hi=q[3],
                taxa=k,cells=len(cells),records=len(train),draws=len(counts),taxon_pair_draws=sum(counts)))
    return models,rows,cells[list(FIELDS)].to_numpy(float)/SCALE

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
        yield sp,native_x,nx,native.block.to_numpy(),x0,x1,(b-a)*100.,c.iloc[l].block.to_numpy()

def native_validation(sp,x,y,g,models,rows):
    # Pair differences within held-out-species native blocks; no fitted focal intercept.
    # Mean squared pair contrast = 2*n/(n-1) times mean centered residual square.
    groups=[np.flatnonzero(g==q) for q in np.unique(g)]
    groups=[i for i in groups if len(i)>=2]
    assert len(groups)>=3
    all_models={"zero":np.zeros(5),**{k:v[0] for k,v in models.items()}}
    loss={}
    for name,b in all_models.items():
        e=y-x@b
        per=np.array([2*len(i)/(len(i)-1)*np.mean((e[i]-e[i].mean())**2) for i in groups])
        loss[name]=(np.average(per,weights=[len(i) for i in groups]),per.mean())
    for name,(m0,m1) in loss.items():
        rows.append(dict(species=sp,model=name,scope="native_within_region_differences",
            cells=sum(map(len,groups)),regions=len(groups),mse_cell_equal=m0,mse_region_equal=m1,
            skill_cell_equal=1-m0/loss["zero"][0],skill_region_equal=1-m1/loss["zero"][1],
            delta_mse_vs_no_bio15_cell_equal=loss["no_bio15"][0]-m0,
            delta_mse_vs_no_bio15_region_equal=loss["no_bio15"][1]-m1))

def transfer(sp,x0,x1,y,g,native_x,macro_x,models,rows):
    dx=x1-x0
    both=lambda ref: np.all((x0>=ref.min(0))&(x0<=ref.max(0))&(x1>=ref.min(0))&(x1<=ref.max(0)),axis=1)
    native_bio15=(np.minimum(x0[:,4],x1[:,4])>=native_x[:,4].min())&(np.maximum(x0[:,4],x1[:,4])<=native_x[:,4].max())
    # Axis-range checks are marginal support, not joint interpolation.
    masks={"all_original_pairs":np.ones(len(y),bool),"marginal_five_axis_support":both(native_x)&both(macro_x)}
    for scope,keep in masks.items():
        ids=np.unique(g[keep])
        for name,beta in {"zero":np.zeros((B+1,5)),**models}.items():
            row=dict(species=sp,scope=scope,model=name,pairs=int(keep.sum()),regions=len(ids),
                original_pairs=len(y),bio15_native_range_pairs=int(native_bio15.sum()),
                native_five_axis_range_pairs=int(both(native_x).sum()),macro_five_axis_range_pairs=int(both(macro_x).sum()))
            if keep.sum()<25 or len(ids)<8:
                row["status"]="insufficient_support";rows.append(row);continue
            a=dx[keep];v=y[keep];block=g[keep]
            p=a@beta[0];z=a@models["no_bio15"][0]
            e=v-p;groups=[np.flatnonzero(block==i) for i in ids]
            mse=lambda residual: (np.mean(residual**2),np.mean([np.mean(residual[i]**2) for i in groups]))
            m0,m1=mse(e);base0,base1=mse(v);other0,other1=mse(v-z)
            w=np.random.default_rng(20261205).multinomial(len(ids),np.full(len(ids),1/len(ids)),size=B)
            denom=w@np.array([len(i) for i in groups])
            obs=(w@np.array([v[i].sum() for i in groups]))/denom
            xbar=(w@np.stack([a[i].sum(0) for i in groups]))/denom[:,None]
            pred=np.einsum("ij,ij->i",xbar,beta[1:])
            resid=obs-pred
            term=a[:,4]*beta[0,4]
            term_boot=xbar[:,4]*beta[1:,4]
            row.update(status="estimated",observed_delta_pp=float(v.mean()),predicted_delta_pp=float(p.mean()),
                bio15_component_pp=float(term.mean()),residual_delta_pp=float(e.mean()),
                observed_lo=float(np.quantile(obs,.025)),observed_hi=float(np.quantile(obs,.975)),
                predicted_lo=float(np.quantile(pred,.025)),predicted_hi=float(np.quantile(pred,.975)),
                residual_lo=float(np.quantile(resid,.025)),residual_hi=float(np.quantile(resid,.975)),
                bio15_component_lo=float(np.quantile(term_boot,.025)),bio15_component_hi=float(np.quantile(term_boot,.975)),
                mse_pair_equal=m0,mse_region_equal=m1,skill_pair_equal=1-m0/base0,skill_region_equal=1-m1/base1,
                delta_mse_vs_no_bio15_pair_equal=other0-m0,delta_mse_vs_no_bio15_region_equal=other1-m1)
            rows.append(row)

def synthetic():
    x=np.array([[4.,1.],[1.,3.]])
    b=np.array([2.,-4.])
    np.testing.assert_allclose(solve(x,x@b),b)
    xx=np.stack([x,x*2]);xy=np.stack([x@b,x@b*2])
    np.testing.assert_allclose(solve(xx,xy),np.stack([b,b]))
    # Centered residual pair formula exactly matches explicit unordered pair differences.
    e=np.array([1.,3.,8.])
    np.testing.assert_allclose(2*len(e)/(len(e)-1)*np.mean((e-e.mean())**2),
        np.mean([(e[i]-e[j])**2 for i in range(len(e)) for j in range(i+1,len(e))]))

def main():
    synthetic();OUT.mkdir(parents=True,exist_ok=True)
    frame=recover_native();coef=[];val=[];pred=[]
    mod1=None;mx=None
    for grain in (1,5):
        models,rows,ref=macro(frame,grain);coef+=rows
        if grain==1:mod1,mx=models,ref
    del frame
    assert mod1 is not None
    for sp,x,y,g,a,b,d,pg in prep_focal():
        native_validation(sp,x,y,g,mod1,val)
        transfer(sp,a,b,d,pg,x,mx,mod1,pred)
    assert len(coef)==18 and len(val)==6 and len(pred)==12
    pd.DataFrame(coef).to_csv(OUT/"macro_lowtail_coefficients.csv",index=False)
    pd.DataFrame(val).to_csv(OUT/"heldout_species_native_validation.csv",index=False)
    pd.DataFrame(pred).to_csv(OUT/"introduced_pair_transfer.csv",index=False)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="FIXED_CROSS_SCALE_BRIDGE_COMPLETE",
        macro_source_records=157822,macro_source_taxa=242,excluded_focal_species=sorted(SPECIES_KEYS),
        focal_taxa_excluded_before_training=True,original_r4_replayed=True,bootstrap_draws=B,
        limits="post-result diagnostic, original native image cohort versus observer-deduplicated focal cohort; climate range checks are marginal; no genotype, fitness or causal attribution"),indent=2)+"\n")
if __name__=="__main__":main()
