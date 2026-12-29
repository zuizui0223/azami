"""Trait-wise R2: fixed historical native source, historical estimator, response-specific validity.

No choice based on outcome. Fit all 15 climate/trait combinations and Holm15
for each comparison arm. Verify that the unmodified complete-cohort baseline
reproduces the previous R2 before reporting the response-specific estimates.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests
from analysis.v5 import part1_v143_v18_regional_covariance as M
from analysis.v4 import s1_climate_trait_hypervolume as H
from final_bridge import read_final,S1,FIELDS

CLIM=H.CLIMATE+M.EXTRA
ARMS=("original_complete","original_trait_all","original_trait_matched",
      "final_trait_matched","final_trait_all")

def aggregate_single(d,col):
    # Identical historical origin, 1-degree medians, and 40-photo/8-cell gate.
    w=d.copy()
    w["_latcell"]=np.floor(w.latitude+90).astype(int)
    w["_loncell"]=np.floor(w.longitude+180).astype(int)
    keys=["accepted_key","_latcell","_loncell"]
    agg={c:(c,"median") for c in (*CLIM,col)}
    agg.update(n_photos=(col,"size"),latitude=("latitude","median"),longitude=("longitude","median"))
    c=w.groupby(keys,sort=True).agg(**agg).reset_index()
    ct=c.groupby("accepted_key",sort=True).agg(ncells=(col,"size"),nphotos=("n_photos","sum"))
    keys=ct.index[(ct.ncells>=H.MIN_CELLS)&(ct.nphotos>=H.MIN_PHOTOS)]
    c=c.loc[c.accepted_key.isin(keys)].copy()
    x=c[list(CLIM)+[col]].to_numpy(float)
    counts=c.accepted_key.value_counts()
    w=c.accepted_key.map(1/counts).to_numpy(float);w/=w.sum()
    mean=np.average(x,axis=0,weights=w);sd=np.sqrt(np.average((x-mean)**2,axis=0,weights=w))
    assert np.isfinite(sd).all() and (sd>1e-10).all()
    z=(x-mean)/sd
    taxa=[];ids=[]
    for k,rows in c.groupby("accepted_key",sort=True):
        if len(rows)<M.h.RAREFIED_CELLS:continue
        # Use indices into the retained cell order, not original raw row labels.
        ii=c.index.get_indexer(rows.index)
        sector=M.h.geographic_sector(rows.longitude.to_numpy(float))
        taxa.append(dict(taxon=str(k),sector=int(np.argmax(np.bincount(sector,minlength=3))),
             x=z[ii,:5],y=z[ii,5:6],geo=rows[["latitude","longitude"]].to_numpy(float)))
        ids.append(k)
    assert len(taxa)==c.accepted_key.nunique()
    return c,taxa,ids

def fit(d,col,k,raw,mp,arm):
    c,taxa,keys=aggregate_single(d,col)
    beta,L,sup=M.projection(taxa)
    assert beta.shape==(5,1)
    lab=M.resolve(raw,keys,mp)
    seed=20261208+10000*k
    T=M.H.prepare([dict(z=np.column_stack([t["x"],t["y"][:,0]]),geo=t["geo"]) for t in taxa],lab,seed,M.H.M)
    theta,det,diag,variances,scale=M.H.estimate(T,True)
    good=bool(diag["converged"] and np.isfinite(theta).all() and np.isfinite(det["nugget"]))
    se=np.full(5,np.nan)
    if good:
        cv,_=M.projection_cov(T,L,theta,det["nugget"],seed);se=np.sqrt(np.maximum(np.diag(cv),0))
    b=beta[:,0];q=norm.ppf(.975)
    result=[dict(cohort=arm,trait=M.TRAITS[k],axis=a,beta=b[j],lo=b[j]-q*se[j],hi=b[j]+q*se[j],
        se=se[j],p_two_sided=2*norm.sf(abs(b[j]/se[j])) if se[j]>0 else np.nan,
        converged=good,taxa=len(taxa),cells=len(c),records=int(c.n_photos.sum()),
        eligible_source_records=len(d),qualified_draws=sup["qualified_draws"])
        for j,a in enumerate(M.B.AXES)]
    return result,dict(cohort=arm,trait=M.TRAITS[k],converged=good,**{k:v for k,v in diag.items() if k!="converged"})

def main(source,receipt,new,out):
    complete,_=M.load_source(source,receipt,M.EXTRA) # authenticates source SHA and original eligibility
    assert (len(complete),complete.accepted_key.nunique())==(157822,242)
    raw=pd.read_csv(source,usecols=["obs_id","accepted_key","taxon_name","latitude","longitude",
        *CLIM,*S1,*[x+"__eligible" for x in S1]],dtype={"obs_id":str},low_memory=False)
    assert len(raw)==313350 and raw.obs_id.notna().all() and raw.obs_id.is_unique
    assert np.array_equal(complete.accepted_key.to_numpy(),raw.loc[complete.index,"accepted_key"].to_numpy())
    latest=read_final(new).set_index("obs_id")
    vals=latest.reindex(raw.obs_id.to_numpy()).set_index(raw.index)
    base=np.isfinite(raw[list(CLIM)+["latitude","longitude"]].to_numpy(float)).all(axis=1)
    base &= raw.latitude.between(-90,90).to_numpy()&raw.longitude.between(-180,180).to_numpy()
    mp0=pd.read_csv(M.S.MAP);mp=dict(zip(mp0.species,mp0.scheme+":"+mp0.section))
    baseline=pd.read_csv(Path(__file__).parent/"results/r2_full_grid.csv").query('cohort=="original_full"')
    out.mkdir(parents=True,exist_ok=False);data=[];diags=[];coverage=[]
    for k,(col,newcol) in enumerate(zip(S1,FIELDS,strict=True)):
        old=raw[col]
        v=vals[newcol]
        valid_old=(base&np.isfinite(old)&raw[col+"__eligible"].fillna(False).eq(True))
        valid_new=(base&np.isfinite(v))
        if k==0:
            valid_old&=old.between(0,180);valid_new&=v.between(0,180)
        elif k==1:
            valid_new&=v.ge(0)
        else:
            valid_new&=v.gt(0)
        matched=valid_old&valid_new
        if k==0:
            np.testing.assert_allclose(old[matched],v[matched],atol=1e-10,rtol=0)
        cols=["accepted_key","latitude","longitude",*CLIM,col]
        f=raw.loc[:,cols]
        g=f.copy();g[col]=v
        coverage.append(dict(trait=M.TRAITS[k],old_all=int(valid_old.sum()),new_all=int(valid_new.sum()),
            matched=int(matched.sum()),old_only=int((valid_old&~valid_new).sum()),
            new_only=int((valid_new&~valid_old).sum()),complete_old=len(complete),
            max_abs_difference=float((old[matched]-v[matched]).abs().max())))
        for name,d in ((ARMS[0],complete[cols]),(ARMS[1],f.loc[valid_old]),(ARMS[2],f.loc[matched]),
                       (ARMS[3],g.loc[matched]),(ARMS[4],g.loc[valid_new])):
            rows,diag=fit(d,col,k,raw,mp,name)
            if name==ARMS[0]:
                ref=baseline[baseline.trait==M.TRAITS[k]].set_index("axis")
                for r in rows:
                    q=ref.loc[r["axis"]]
                    assert (r["taxa"],r["cells"],r["records"])==(63,7117,153843)
                    for key in ["beta","lo","hi"]:
                        np.testing.assert_allclose(r[key],q[key],atol=1e-9 if key=="beta" else 5e-5,rtol=1e-9 if key=="beta" else 5e-4)
            data.extend(rows);diags.append(diag)
            print("R2",name,M.TRAITS[k],json.dumps(rows),flush=True)
            t=pd.DataFrame(data);t["holm15_p"]=np.nan
            for _,q in t.groupby("cohort"):
                if len(q)==15 and q["p_two_sided"].notna().all():
                    t.loc[q.index,"holm15_p"]=multipletests(q.p_two_sided,method="holm")[1]
            t.to_csv(out/"r2_traitwise.csv",index=False)
            pd.DataFrame(diags).to_csv(out/"diagnostics.csv",index=False)
            pd.DataFrame(coverage).to_csv(out/"coverage.csv",index=False)
    assert len(data)==75
    print("PASS all response-specific climate fits attempted; baseline reproduced")
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("source","receipt","new","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();main(a.source,a.receipt,a.new,a.out)
