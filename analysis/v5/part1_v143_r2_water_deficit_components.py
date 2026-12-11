"""Matched V14.3 annual deficit versus seasonal alignment: exact nesting."""
import argparse, gc, hashlib, io, json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests
from analysis.v5 import part1_v143_r2_water_deficit as R
from analysis.v5 import part1_v143_r2_water_deficit_matched as M

X,C,H,S,B,h=R.X,R.C,R.H,R.S,R.B,R.h
PR268_SHA="d321cdac01b5c6492b4ecad9c7387e05b7c5f3fd52c65033e573f5f841eb339a"
AX7=R.AXES
AX8=(*AX7[:6],"annual_mean_3m_deficit","seasonal_deficit_deviation")
TRAITS=R.TRAITS
# Fit [original six, D3, A], then report [original six, A, E],
# where D3=A+E in identical physical and centered units.
U=np.eye(8)
U[6,7]=1
U[7,:]=0
U[7,6]=1

def augment(t):
    return np.column_stack((R.augment(t),t["annual"]))

def components(month,pr,pet):
    d=R.deficit(month,pr,pet)
    ok=np.isfinite(pr).all(1)&np.isfinite(pet).all(1)&(pr>=0).all(1)&(pet>=0).all(1)
    a=np.maximum(pet-pr,0).sum(1)/4
    a[~ok]=np.nan
    return d,a

def projection8(taxa):
    z=[augment(t) for t in taxa]
    sector=np.array([t["sector"] for t in taxa])
    rng=np.random.default_rng(20261109)
    L=[np.zeros((8,len(v))) for v in z]
    counts=[]
    for _ in range(R.DRAWS):
        ix=[rng.choice(len(t["x"]),8,replace=False) for t in taxa]
        x0=np.stack([t["x"][p] for t,p in zip(taxa,ix,strict=True)])
        x=np.stack([v[p] for v,p in zip(z,ix,strict=True)])
        y=np.stack([t["y"][p] for t,p in zip(taxa,ix,strict=True)])
        pairs,support=h.matched_pairs(x0,y,sector,C.THRESH)
        assert support["status"]=="qualified"
        i,j=pairs["i"],pairs["j"];n=len(i);counts.append(n)
        degree=np.bincount(np.r_[i,j],minlength=len(taxa))
        for k,p in enumerate(ix):
            L[k][:,p]+=(x[k]-x[k].mean(0)).T*(degree[k]/(8*n))
    A=sum(s@v for s,v in zip(L,z,strict=True))/R.DRAWS
    A=(A+A.T)/2
    cond=float(np.linalg.cond(A));assert cond<1e8
    L=[np.linalg.solve(A,s/R.DRAWS) for s in L]
    np.testing.assert_allclose(sum(s@v for s,v in zip(L,z,strict=True)),np.eye(8),atol=1e-10)
    for s in L:np.testing.assert_allclose(s.sum(1),0,atol=1e-10)
    beta=sum(s@t["y"] for s,t in zip(L,taxa,strict=True))
    return beta,L,A,cond

def bootstrap8(taxa,grain,replicates=R.N_BOOT):
    k=len(taxa);z=[augment(t) for t in taxa]
    sector=np.array([t["sector"] for t in taxa])
    blocks=[R.geographic_blocks(t["geo"]) for t in taxa]
    mult=np.random.default_rng(R.SEED+grain).multinomial(k,np.full(k,1/k),size=replicates)
    bm=np.random.default_rng(R.SEED).exponential(size=(replicates,R.N_BLOCKS))
    modes={"point":np.ones((1,k)),"taxon":mult,"crossed":mult}
    acc={key:[np.zeros((len(v),8,8)),np.zeros((len(v),8,3)),np.ones(len(v),bool)] for key,v in modes.items()}
    rng=np.random.default_rng(20261109)
    for _ in range(R.DRAWS):
        ix=[rng.choice(len(t["x"]),8,replace=False) for t in taxa]
        x0=np.stack([t["x"][p] for t,p in zip(taxa,ix,strict=True)])
        x=np.stack([v[p] for v,p in zip(z,ix,strict=True)])
        y=np.stack([t["y"][p] for t,p in zip(taxa,ix,strict=True)])
        b=np.stack([v[p] for v,p in zip(blocks,ix,strict=True)])
        pairs,support=h.matched_pairs(x0,y,sector,C.THRESH);assert support["status"]=="qualified"
        i,j=pairs["i"],pairs["j"]
        base=R.endpoint_moments(x,y,np.ones((1,k,8)))
        cross=R.endpoint_moments(x,y,bm[:,b])
        for key,m in modes.items():
            nw,ok=R.node_weights(m,i,j,k)
            cx,cy=cross if key=="crossed" else base
            acc[key][0]+=R.pool(nw,cx)/R.DRAWS
            acc[key][1]+=R.pool(nw,cy)/R.DRAWS
            acc[key][2]&=ok
    out={}
    for key,(xx,xy,ok) in acc.items():
        q7=R.fit(xx[:,:7,:7],xy[:,:7],ok)
        q8=R.fit(xx,xy,ok)
        out[key]=(q7,np.einsum("ij,bjk->bik",U,q8))
    return out

def interval_samples(v,alpha=.05):
    ok=np.isfinite(v).all(axis=(1,2))
    assert ok.sum()>=.95*len(ok)
    return np.quantile(v[ok],[alpha/2,1-alpha/2],axis=0),int(ok.sum())

def load_previous(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==PR268_SHA
    with ZipFile(path) as z:
        assert z.testzip() is None
        rec=json.loads(z.read("receipt.json"));assert rec["status"]=="V143_R2_WATER_DEFICIT_MATCHED_COMPLETE"
        f=pd.read_csv(z.open("coefficients.csv"))
        cv=pd.read_csv(z.open("joint_covariance.csv"))
        coverage=pd.read_csv(z.open("coverage.csv"),dtype={"grain":str})
        climate=json.loads(z.read("climate_receipt.json"))
    assert len(f)==156 and len(cv)==2028
    f=f[f.model=="M4_water_deficit"].set_index(["variant","degrees","trait","axis"])
    assert len(f)==84 and f.index.is_unique
    return f,cv,coverage,climate

def selftest():
    R.selftest()
    rng=np.random.default_rng(912)
    p=rng.uniform(0,50,(3,12));e=rng.uniform(0,80,(3,12))
    d,a=components(np.array([1.,2.,12.]),p,e)
    all_windows=np.stack([R.deficit(np.full(3,m),p,e) for m in range(1,13)],axis=1)
    np.testing.assert_allclose(a,all_windows.mean(1))
    # Equal component coefficients imply the old single D3 coefficient.
    w=rng.normal(size=(10,8));raw=rng.normal(size=(8,3))
    comp=w.copy();comp[:,6]=w[:,7];comp[:,7]=w[:,6]-w[:,7]
    np.testing.assert_allclose(w@raw,comp@(U@raw))
    taxa=[dict(x=rng.normal(0,.1,(12,5)),sector=i%3,
        deficit=rng.normal(size=12),annual=rng.normal(size=12),
        geo=rng.uniform([-70,-175],[70,175],(12,2))) for i in range(12)]
    for t in taxa:t["y"]=augment(t)@raw+rng.normal(size=(1,3))
    b8,L8,A,cond=projection8(taxa)
    np.testing.assert_allclose(b8,raw,atol=1e-9)
    b7,*_=R.projection(taxa,True)
    boot=bootstrap8(taxa,1,16)
    np.testing.assert_allclose(boot["point"][0][0],b7,atol=1e-10)
    np.testing.assert_allclose(boot["point"][1][0],U@b8,atol=1e-10)
    print("PASS annual mean identity, exact nested transform, projection and paired bootstrap",flush=True)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--self-test",action="store_true")
    for k in ("source","receipt","metadata","prior","climate-dir","out"):
        ap.add_argument("--"+k,type=Path)
    a=ap.parse_args();selftest()
    if a.self_test:return
    assert all(getattr(a,k) is not None for k in ("source","receipt","metadata","prior","climate_dir","out"))
    prior,pc,oldcov,oldclim=load_previous(a.prior)
    d,prov=C.load_source(a.source,a.receipt,C.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    header=pd.read_csv(a.source,nrows=0).columns
    cols=["obs_id","accepted_key","taxon_name","latitude","longitude"]
    raw=pd.read_csv(a.source,usecols=cols+(["observed_on"] if "observed_on" in header else []),
        dtype={"obs_id":str},low_memory=False)
    assert len(raw)==313350 and raw.obs_id.is_unique
    frame=raw.loc[d.index].copy()
    np.testing.assert_array_equal(frame[["accepted_key","latitude","longitude"]].to_numpy(),
        d[["accepted_key","latitude","longitude"]].to_numpy())
    month=pd.to_datetime(R.date_column(frame,a.metadata),format="mixed",errors="coerce",utc=True).dt.month.to_numpy(float)
    vals,clim=R.monthly(frame,a.climate_dir)
    M.check_climate(clim,oldclim)
    d["water_deficit"],d["annual_baseline"]=components(month,vals["pr"],vals["pet"])
    valid=np.isfinite(d.water_deficit)
    np.testing.assert_array_equal(valid,np.isfinite(d.annual_baseline))
    assert len(d)-int(valid.sum())==1 and d.loc[valid,"accepted_key"].nunique()==242
    complete=d.loc[valid].copy()
    coverage=[dict(grain="all_original",records=len(d),valid_records=int(valid.sum()),
        dated_records=int(np.isfinite(month).sum()),taxa=d.accepted_key.nunique(),valid_taxa=complete.accepted_key.nunique())]
    for deg in (1,5):
        c,_=C.geo_aggregate(d,deg,C.EXTRA)
        keys=c[["accepted_key","_latcell","_loncell"]]
        t=d.assign(_latcell=np.floor((d.latitude+90)/deg).astype(int),_loncell=np.floor((d.longitude+180)/deg).astype(int))
        s=t.merge(keys,on=["accepted_key","_latcell","_loncell"],how="inner",validate="many_to_one")
        good=s[np.isfinite(s.water_deficit)]
        coverage.append(dict(grain=deg,records=len(s),valid_records=len(good),taxa=c.accepted_key.nunique(),
            valid_taxa=good.accepted_key.nunique(),cells=len(c),cells_with_valid=good.groupby(["accepted_key","_latcell","_loncell"]).ngroups))
    pd.testing.assert_frame_equal(pd.DataFrame(coverage).astype({"grain":str}),oldcov,check_dtype=False)
    del vals,frame;gc.collect()
    diag=pd.read_csv(io.StringIO(X.DIAG_CSV)).set_index(["degrees","trait"])
    mp0=pd.read_csv(S.MAP);assert len(mp0)==174 and mp0.species.is_unique
    mp=dict(zip(mp0.species,mp0.scheme+":"+mp0.section))
    rows=[];changes=[];contrasts=[];support=[];covrows=[];climrows=[]
    crit=norm.ppf(.975)
    for deg in (1,5):
        extra=(*C.EXTRA,"water_deficit","annual_baseline")
        full,_=C.geo_aggregate(d,deg,extra);cc,_=C.geo_aggregate(complete,deg,extra)
        keys0=["accepted_key","_latcell","_loncell"]
        pd.testing.assert_frame_equal(full[keys0].reset_index(drop=True),cc[keys0].reset_index(drop=True))
        np.testing.assert_allclose(full[["water_deficit","annual_baseline"]],cc[["water_deficit","annual_baseline"]],rtol=0,atol=0)
        z0,sc=C.standardise_cells(full,extra)
        numeric=list(sc["global_mean"])
        ds=sc["global_sd"]["water_deficit"]
        am=sc["global_mean"]["annual_baseline"]
        dm=sc["global_mean"]["water_deficit"]
        original_taxa=M.make_taxa(z0)
        for variant,c in (("original_cells",full),("complete_case",cc)):
            z=c.copy()
            for j,axis in enumerate(numeric):
                z["_z"+str(j)]=(z[axis].to_numpy(float)-sc["global_mean"][axis])/sc["global_sd"][axis]
            taxa=M.make_taxa(z)
            for t,(_,g) in zip(taxa,z.groupby("accepted_key",sort=True),strict=True):
                t["annual"]=(g.annual_baseline.to_numpy(float)-am)/ds
                ev=(g.water_deficit.to_numpy(float)-g.annual_baseline.to_numpy(float)-(dm-am))/ds
                np.testing.assert_allclose(t["deficit"],t["annual"]+ev,atol=1e-12,rtol=1e-12)
            assert (len(taxa),len(z),int(c.n_photos.sum()))==(C.EXPECTED[deg][0],C.EXPECTED[deg][1],C.EXPECTED[deg][2]-(variant=="complete_case"))
            assert M.compare_graphs(original_taxa,taxa)==0
            keys=list(z.groupby("accepted_key",sort=True).groups)
            lab=C.resolve(raw,keys,mp);assert int((lab!="unmapped").sum())=={1:53,5:29}[deg]
            b7,L7,A7,s7=R.projection(taxa,True)
            raw8,L8,A8,cond=projection8(taxa)
            b8=U@raw8;L8=[U@v for v in L8]
            np.testing.assert_allclose(A8[:7,:7],A7,atol=1e-10,rtol=1e-9)
            boot=bootstrap8(taxa,deg)
            for i,b in enumerate((b7,b8)):np.testing.assert_allclose(boot["point"][i][0],b,atol=1e-10)
            intervals={};counts={};delta={};ct={}
            for mode in ("taxon","crossed"):
                q7,q8=boot[mode]
                for j,v in enumerate((q7,q8)):
                    intervals[mode,j],counts[f"{mode}_{7+j}"]=interval_samples(v)
                delta[mode],counts[f"{mode}_paired"]=interval_samples(q8[:,:6]-q7[:,:6])
                vv=np.stack((q8[:,6],q8[:,7],q8[:,6]-q8[:,7]),axis=1)
                ct[mode],_=interval_samples(vv)
                if mode=="crossed":ct["family"],_=interval_samples(vv,.05/3)
            joint=[np.vstack((u,v)) for u,v in zip(L7,L8,strict=True)]
            support.append(dict(variant=variant,degrees=deg,taxa=len(taxa),cells=len(z),records=int(c.n_photos.sum()),
                original_D3_sd_mm=ds,annual_baseline_mean_mm=am,seasonal_deviation_mean_mm=dm-am,
                annual_baseline_sd_mm=sc["global_sd"]["annual_baseline"],design_condition=cond,**counts))
            xx=np.vstack([augment(t) for t in taxa])
            # Convert the predictors (not coefficients) to A and E.
            xx[:,6:8]=np.column_stack((xx[:,7].copy(),xx[:,6]-xx[:,7]))
            w=np.concatenate([np.full(len(t["x"]),1/(len(taxa)*len(t["x"]))) for t in taxa])
            xc=xx-w@xx;v=(xc*w[:,None]).T@xc
            for j,axis in enumerate(AX8[6:],start=6):
                climrows.append(dict(variant=variant,degrees=deg,axis=axis,
                    min_mm=float(xx[:,j].min()*ds+(am if j==6 else dm-am)),
                    max_mm=float(xx[:,j].max()*ds+(am if j==6 else dm-am)),
                    sd_mm=float(np.sqrt(v[j,j])*ds),corr_other_component=float(v[6,7]/np.sqrt(v[6,6]*v[7,7]))))
            for k,trait in enumerate(TRAITS):
                q=diag.loc[(deg,trait)];assert bool(q.converged)
                nug=float(q.estimated_nugget)
                vv=q[["taxon_intercept_variance","taxon_slope_variance","section_intercept_variance","section_slope_variance","spatial_gp_nominal_variance"]].to_numpy(float)
                theta=np.log(np.r_[vv/nug,float(q.fitted_gp_scale_km)])
                seed=20261208+10000*k
                T=H.prepare([dict(z=np.column_stack((t["x"],t["y"][:,k])),geo=t["geo"]) for t in taxa],lab,seed,H.M)
                cv,parts=X.covariance(T,joint,theta,nug,seed)
                old=pc[(pc.variant==variant)&(pc.degrees==deg)&(pc.trait==trait)].pivot(index="i",columns="j",values="cov").to_numpy()[6:,6:]
                np.testing.assert_allclose(cv[:7,:7],old,atol=1e-8,rtol=1e-7)
                for model,j,bb,start,axes in (("M4_water_deficit",0,b7,0,AX7),("M5_deficit_components",1,b8,7,AX8)):
                    for i,axis in enumerate(axes):
                        idx=start+i;b=float(bb[i,k]);se,lo,hi=X.interval(b,cv[idx,idx],crit)
                        tlo,thi=intervals["taxon",j][:,i,k];clo,chi=intervals["crossed",j][:,i,k]
                        if j==0:
                            ref=prior.loc[(variant,deg,trait,axis)]
                            np.testing.assert_allclose([b,se,lo,hi,tlo,thi,clo,chi],ref[["beta","conditional_model_se","conditional_model_lo","conditional_model_hi","taxon_lo","taxon_hi","crossed_lo","crossed_hi"]].to_numpy(float),atol=1e-8,rtol=1e-7)
                        rows.append(dict(variant=variant,degrees=deg,trait=trait,model=model,axis=axis,beta=b,se=se,lo=lo,hi=hi,nominal_p=float(2*norm.sf(abs(b/se))) if se>0 else np.nan,taxon_lo=tlo,taxon_hi=thi,crossed_lo=clo,crossed_hi=chi))
                for i,axis in enumerate(AX7[:6]):
                    u=np.zeros(15);u[i]=-1;u[7+i]=1
                    v=float(b8[i,k]-b7[i,k]);se,lo,hi=X.interval(v,u@cv@u,crit)
                    tlo,thi=delta["taxon"][:,i,k];clo,chi=delta["crossed"][:,i,k]
                    changes.append(dict(variant=variant,degrees=deg,trait=trait,axis=axis,beta_change=v,se=se,lo=lo,hi=hi,taxon_lo=tlo,taxon_hi=thi,crossed_lo=clo,crossed_hi=chi))
                for j,name in enumerate((*AX8[6:],"annual_minus_seasonal")):
                    u=np.zeros(15);u[13]=1 if j!=1 else 0;u[14]=1 if j==1 else (-1 if j==2 else 0)
                    b=float(u[13]*b8[6,k]+u[14]*b8[7,k]);se,lo,hi=X.interval(b,u@cv@u,crit)
                    tlo,thi=ct["taxon"][:,j,k];clo,chi=ct["crossed"][:,j,k];flo,fhi=ct["family"][:,j,k]
                    contrasts.append(dict(variant=variant,degrees=deg,trait=trait,contrast=name,beta=b,se=se,lo=lo,hi=hi,nominal_p=float(2*norm.sf(abs(b/se))) if se>0 else np.nan,taxon_lo=tlo,taxon_hi=thi,crossed_lo=clo,crossed_hi=chi,crossed_family_lo=flo,crossed_family_hi=fhi,primary=(variant=="original_cells" and deg==1 and trait=="chroma")))
                for i in range(15):
                    for j in range(15):covrows.append(dict(variant=variant,degrees=deg,trait=trait,i=i,j=j,cov=float(cv[i,j])))
                del T;gc.collect()
            print("PASS old seven-column replay and component fit",deg,variant,flush=True)
    f=pd.DataFrame(contrasts);f["holm3"]=np.nan
    p=f[f.primary];assert len(p)==3
    f.loc[p.index,"holm3"]=multipletests(p.nominal_p.fillna(1),method="holm")[1]
    assert len(rows)==180 and len(changes)==72 and len(contrasts)==36 and len(covrows)==2700 and len(support)==4 and len(climrows)==8
    a.out.mkdir(parents=True,exist_ok=False)
    for name,tab in (("coefficients",rows),("paired_changes",changes),("components",f),("support",support),("joint_covariance",covrows),("climate_structure",climrows),("coverage",coverage)):
        pd.DataFrame(tab).to_csv(a.out/(name+".csv"),index=False)
    (a.out/"climate_receipt.json").write_text(json.dumps(clim,indent=2)+"\n")
    (a.out/"receipt.json").write_text(json.dumps(dict(status="V143_R2_WATER_DEFICIT_COMPONENTS_COMPLETE",source=prov,prior_sha256=PR268_SHA,
        original_seven_predictor_replays=84,primary_family=3,
        limitations="Post hoc matched regional sensitivity; components share original D3 physical scale. E is difference of regional medians, not median photo-level deviations. Climate normals, fixed covariance, no actual plant stress, causal mechanism or independent replication."),indent=2)+"\n")
    print(f[f.primary].to_csv(index=False),flush=True)

if __name__=="__main__":main()
