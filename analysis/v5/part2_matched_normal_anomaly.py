"""Matched CRU normal versus actual anomaly, preserving original strict fits."""
import hashlib
import json
import sys
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from analysis.v5 import part2_interannual_thermal as M
from analysis.v5 import part2_life_stage_thermal_sparse as S

OUT=M.ROOT/"part2_matched_normal_anomaly"
PRIOR=M.ROOT/"private/azami_pr261interannual.zip"
SHA="3eb22573a5b51f48b142a33b962d5e825da9ea0018134931bf705ca39a6c3b0a"
NORMAL_NAMES=["normal_temp_C","normal_prec_100mm","normal_cloud_10pp"]
NAMES=M.ENDPOINTS+[f"{k}_{tr}" for k in ("middle","direction") for tr in M.TRAITS]
TRANS=np.zeros((9,15))
TRANS[:,:9]=np.eye(9)
for j in range(3):
    TRANS[3+j,9+j]=-1;TRANS[6+j,9+j]=-1
    TRANS[3+j,12+j]=-1;TRANS[6+j,12+j]=1
BASELINE=None
CURRENT_NORMAL=None
OLD_ANOMALY=M.anomaly
OLD_WINDOW=M.window
OLD_SELF_TEST=M.self_test

def read_prior():
    assert hashlib.sha256(PRIOR.read_bytes()).hexdigest()==SHA
    with ZipFile(PRIOR) as z:
        assert z.testzip() is None
        r=json.loads(z.read("receipt.json"))
        assert r["status"]=="COMPLETE" and len(r["source_receipts"])==12
        return r,pd.read_csv(z.open("coefficients.csv")),pd.read_csv(z.open("coverage.csv"))

def check_receipts(receipt):
    old,_,_=read_prior()
    a={(x["variable"],x["first_year"],x["last_year"]):x for x in old["source_receipts"]}
    assert len(receipt)==len(a)==12
    for x in receipt:
        y=a[x["variable"],x["first_year"],x["last_year"]]
        for k in ("url","compressed_sha256","netcdf_sha256","units","shape"):
            assert x[k]==y[k],("SOURCE_REPLAY",k,x["variable"],x["first_year"])

def capture_anomaly(x):
    global BASELINE
    z,count=OLD_ANOMALY(x)
    b=x[:360].reshape(30,12,*x.shape[1:])
    BASELINE=np.divide(np.nansum(b,axis=0,dtype=float),count,
                       out=np.full(count.shape,np.nan),where=count>=20)
    return z,count

def capture_window(z,month_id,px,lead=0):
    global CURRENT_NORMAL
    a=OLD_WINDOW(z,month_id,px,lead)
    if lead==0:
        idx=(month_id[:,None]+np.array([-3,-2,-1]))%12
        CURRENT_NORMAL=BASELINE[idx,px[:,None],:].mean(1)/M.SCALE
    return a

def joint_fit(x,y,pixel,month,year,user,w,observer):
    groups=[M.indices(pixel),M.indices(year*12+month)]
    if observer:groups.append(M.indices(user))
    while len(groups)<4:groups.append(np.zeros(len(w),int))
    before=len(S.DIAG)
    z,it,err=S.sparse_projection(np.column_stack((x,y)),groups,w)
    assert len(S.DIAG)==before+1
    d=dict(S.DIAG[-1])
    if z is None:return None,dict(**d,fit_status="projection_failed")
    p=x.shape[1];a=z[:,:p];b=z[:,p:]
    cross=a.T@(w[:,None]*a);cond=float(np.linalg.cond(cross))
    d.update(rank=int(np.linalg.matrix_rank(cross)),condition=cond,
        residual_temp_sd=float(np.sqrt(np.average(a[:,0]**2,weights=w))),
        residual_normal_temp_sd=float(np.sqrt(np.average(a[:,3]**2,weights=w))))
    if d["rank"]<p or not np.isfinite(cond) or cond>1e12:
        return None,dict(**d,fit_status="rank_or_condition_gate")
    inv=np.linalg.inv(cross);beta=inv@(a.T@(w[:,None]*b));e=b-a@beta
    score=w[:,None,None]*(a@inv)[:,:,None]*e[:,None,:]
    np.testing.assert_allclose(a.T@(w[:,None]*e),0,atol=1e-6,rtol=0)
    return (beta,score),dict(**d,fit_status="complete")

def transform(beta,score):
    return beta@TRANS,score@TRANS

def emit(base,term,beta,score,p,u,block):
    se,v=M.twoway(score,p,u);sb,vb=M.twoway(score,block,u)
    if len(np.unique(block))<8:sb[:]=np.nan
    return [dict(**base,term=term,endpoint=ep,coefficient=float(beta[j]),
        pixel_observer_se=se[j],pixel_observer_lower=beta[j]-1.96*se[j],
        pixel_observer_upper=beta[j]+1.96*se[j],block_observer_se=sb[j],
        block_observer_lower=beta[j]-1.96*sb[j],block_observer_upper=beta[j]+1.96*sb[j],
        pixel_observer_variance=v[j],block_observer_variance=vb[j]) for j,ep in enumerate(NAMES)]

def analyse(sp,frame,n,y,cut,past,lead,pixel,month,year,date_ok):
    normal=CURRENT_NORMAL.copy();assert normal.shape==past.shape
    valid=date_ok&np.isfinite(past).all(1)
    assert np.isfinite(normal[valid]).all()
    u=M.indices(frame.user_id.astype(str).to_numpy())
    lat=frame.latitude.to_numpy(float);lon=frame.longitude.to_numpy(float)
    block=np.minimum(np.floor((lat+90)/20).astype(int),8)*18+np.minimum(np.floor((lon+180)/20).astype(int),17)
    Y=np.column_stack((y,(y<cut[0]).astype(float),(y>cut[1]).astype(float)))
    out=[];support=[];coverage=[];saved={}
    for rg,mask in (("native",np.arange(len(frame))<n),("introduced",np.arange(len(frame))>=n)):
        good=mask&valid
        p0=np.flatnonzero(good);p0=p0[M.multiyear(pixel[p0],month[p0],year[p0])]
        q=p0[np.isfinite(lead[p0]).all(1)];q=q[M.multiyear(pixel[q],month[q],year[q])]
        coverage.append(dict(species=sp,range_state=rg,original_records=int(mask.sum()),
            dated_in_2001_2025=int((mask&date_ok).sum()),
            temp_complete=int((mask&date_ok&np.isfinite(past[:,0])).sum()),
            precip_complete=int((mask&date_ok&np.isfinite(past[:,1])).sum()),
            cloud_complete=int((mask&date_ok&np.isfinite(past[:,2])).sum()),
            all_three_complete=int(good.sum()),primary_multiyear_records=len(p0),
            primary_pixels=len(np.unique(pixel[p0])),primary_observers=len(np.unique(u[p0])),
            lead_common_records=len(q),lead_common_pixels=len(np.unique(pixel[q]))))
        for spec,ix in (("primary",p0),("matched_normal_anomaly",p0),("lead_subset_joint",q)):
            joint=spec=="matched_normal_anomaly";future=spec=="lead_subset_joint"
            x=np.column_stack((past[ix],normal[ix])) if joint else (
                np.column_stack((past[ix],lead[ix,0])) if future else past[ix])
            terms=M.TERMS+(NORMAL_NAMES if joint else ["lead_temp_anomaly_C"] if future else [])
            p=pixel[ix];uu=u[ix];bb=block[ix]
            for weight in ("record","observer"):
                for obs in (False,True):
                    base=dict(species=sp,range_state=rg,spec=spec,weight=weight,observer_FE=obs,
                        records=len(ix),pixels=len(np.unique(p)),observers=len(np.unique(uu)),blocks=len(np.unique(bb)))
                    if len(ix)<100 or min(base["pixels"],base["observers"])<20:
                        support.append(dict(**base,fit_status="insufficient_support"));continue
                    w=np.ones(len(ix))
                    if weight=="observer":
                        gi=M.indices(uu);w=1/np.bincount(gi)[gi]
                    w=w/w.mean()
                    fit,d=joint_fit(x,Y[ix],p,month[ix],year[ix],uu,w,obs) if joint else (
                        M.fit_one(x,Y[ix],p,month[ix],year[ix],uu,bb,w,obs))
                    d.pop("records",None);support.append(dict(**base,**d))
                    if fit is None:continue
                    beta,score=transform(*fit)
                    np.testing.assert_allclose(beta[:,3:6]+beta[:,6:9]+beta[:,9:12],0,atol=1e-12)
                    np.testing.assert_allclose(score[:,:,3:6]+score[:,:,6:9]+score[:,:,9:12],0,atol=1e-12)
                    pairs=[(term,beta[j],score[:,j,:]) for j,term in enumerate(terms)]
                    if future:pairs.append(("antecedent_minus_lead",beta[0]-beta[-1],score[:,0,:]-score[:,-1,:]))
                    if joint:pairs.append(("normal_minus_anomaly_temp",beta[3]-beta[0],score[:,3,:]-score[:,0,:]))
                    for term,b,s in pairs:
                        out.extend(emit(base,term,b,s,p,uu,bb))
                        if spec!="lead_subset_joint" and term in ("temp_anomaly_C","normal_temp_C","normal_minus_anomaly_temp"):
                            saved[(rg,spec,weight,obs,term)]=(b,s,p,uu,bb)
    direct=[]
    for spec in ("primary","matched_normal_anomaly"):
        for weight in ("record","observer"):
            for obs in (False,True):
                for term in ("temp_anomaly_C","normal_temp_C","normal_minus_anomaly_temp"):
                    a=saved.get(("native",spec,weight,obs,term));b=saved.get(("introduced",spec,weight,obs,term))
                    if a is None or b is None:continue
                    base=dict(species=sp,spec=spec,weight=weight,observer_FE=obs)
                    direct.extend(emit(base,term,b[0]-a[0],np.vstack((-a[1],b[1])),
                        np.r_[a[2],b[2]],np.r_[a[3],b[3]],np.r_[a[4],b[4]]))
    return out,support,coverage,direct

def self_test():
    OLD_SELF_TEST()
    rng=np.random.default_rng(1211)
    n=240;p=np.tile(np.arange(12),20);yr=np.repeat(np.arange(20)+2000,12)
    mo=(yr-2000)%4;u=np.tile(np.arange(40),6)
    x=rng.normal(size=(n,6));b=rng.normal(size=(6,9));w=rng.uniform(.2,2,n)
    y=x@b+rng.normal(size=(12,9))[p]+rng.normal(size=(20,9))[yr-2000]+rng.normal(size=(40,9))[u]
    fit,d=joint_fit(x,y,p,mo,yr,u,w,True)
    assert fit is not None
    np.testing.assert_allclose(fit[0],b,atol=1e-8)
    v,s=transform(*fit)
    np.testing.assert_allclose(v[:,9:12],-b[:,3:6]-b[:,6:9],atol=1e-8)
    np.testing.assert_allclose(s[:,:,9:12],-s[:,:,3:6]-s[:,:,6:9],atol=1e-12)
    S.DIAG.clear()
    print("PASS matched known normal/anomaly slopes, exact frequency and score contrast",flush=True)

def verify():
    r,old,coverage=read_prior()
    a=pd.read_csv(OUT/"coverage.csv");k=["species","range_state"]
    pd.testing.assert_frame_equal(a.sort_values(k).reset_index(drop=True),coverage.sort_values(k).reset_index(drop=True),check_dtype=False)
    new=pd.read_csv(OUT/"coefficients.csv")
    k=["species","range_state","spec","weight","observer_FE","term","endpoint"]
    old=old[old.spec.isin(["primary","lead_subset_joint"])]
    j=old.merge(new,on=k,validate="one_to_one",suffixes=("_old","_new"));assert len(j)==len(old)==1152
    errs={}
    for c in ("coefficient","pixel_observer_se","pixel_observer_lower","pixel_observer_upper",
              "block_observer_se","block_observer_lower","block_observer_upper",
              "pixel_observer_variance","block_observer_variance"):
        u=j[c+"_old"].to_numpy();v=j[c+"_new"].to_numpy()
        assert np.array_equal(np.isnan(u),np.isnan(v))
        errs[c]=float(np.nanmax(abs(u-v)))
    assert max(errs.values())<1e-7,errs
    p=OUT/"receipt.json";res=json.loads(p.read_text())
    res.update(prior_interannual_sha256=SHA,prior_original_fit_replay_rows=len(j),
               prior_original_fit_replay_max=errs,normal_anomaly_matched=True)
    p.write_text(json.dumps(res,indent=2,allow_nan=False)+"\n")
    print("VERIFIED original strict/lead outputs",len(j),errs,flush=True)

def main():
    self_test()
    check_receipts(json.loads((M.TEMP/"source_receipt.json").read_text()))
    M.anomaly=capture_anomaly;M.window=capture_window;M.analyse_species=analyse
    M.OUT=OUT
    M.main()
    verify()

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    elif "--prepare-public" in sys.argv:check_receipts(M.prepare_public())
    else:main()
