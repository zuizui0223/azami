"""Fixed R1 sensitivity to the rotation-sensitive outline and sparse taxa.
No new geographic scales, bandwidth, covariance specification or selection.
"""
import argparse,json,re
from pathlib import Path
import numpy as np
import pandas as pd
from itertools import product
from scipy.ndimage import gaussian_filter
from analysis.v5 import r1_within_dyadic_distributions as W
from analysis.v5 import r1_dyadic_refit as R
A,D,N,F=W.A,W.D,W.N,W.F
ROOT=Path("analysis/v5/results")
METRICS=W.METRICS

def marginal(a):
    # Integrate out the third trait (outline) from the same normalized KDE.
    # The 2D HDR must be reconstructed, not projected from the 3D HDR mask.
    p=a["p"].sum(axis=2,dtype=np.float64)
    np.testing.assert_allclose(p.sum(),1.,atol=2e-7,rtol=0)
    p/=p.sum()
    v=np.sort(p.ravel())[::-1];th=v[np.searchsorted(np.cumsum(v),D.Q)]
    mask=p>=th
    return dict(lo=a["lo"][:2],hi=a["hi"][:2],p=p,mask=mask,n=int(mask.sum()),mass=float(p[mask].sum()))

def selftest():
    W.selftest()
    rng=np.random.default_rng(871)
    z=rng.normal(size=(37,3));w=rng.uniform(.1,1,len(z));w/=w.sum()
    a=marginal(W.weighted_hdr(z,w,.25))
    step=.25;u=z[:,:2]/step;b=np.floor(u).astype(int);f=u-b
    p=np.zeros(tuple(a["hi"]-a["lo"]))
    for o in product((0,1),repeat=2):
        o=np.array(o);idx=b+o-a["lo"]
        np.add.at(p,tuple(idx.T),np.prod(np.where(o,f,1-f),axis=1)*w)
    p=gaussian_filter(p,D.H/step,mode="constant",truncate=4.)
    np.testing.assert_allclose(a["p"],p,atol=3e-9,rtol=2e-6)
    np.testing.assert_allclose(D.trait_pair(a,a)[:2],[1,1],atol=1e-8)
    print("PASS marginal KDE equals independent direct two-dimensional deposition; HDR recomputed",flush=True)

def setup(source,receipt):
    d,prov=D.B.load_source(source,receipt,D.B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    assert tuple(D.B.PHENOTYPE)==("orientation_image_vertical_angle","corolla_lab_chroma","capitulum_outline_aspect_ratio")
    taxa,mu,sd=D.B.prepare(d,"photo_equal")
    raw=pd.read_csv(source,usecols=["accepted_key","taxon_name"],low_memory=False)
    keys=list(d.groupby("accepted_key",sort=True).groups)
    table=pd.read_csv(D.S.MAP);assert len(table)==174 and table.species.is_unique
    lab=D.resolve(raw,keys,dict(zip(table.species,table.scheme+":"+table.section)))
    assert int((lab!="unmapped").sum())==100
    return d,prov,taxa,mu,sd,lab

def export(out,frames,rec):
    out.mkdir(parents=True,exist_ok=False)
    for name,rows in frames.items():
        df=pd.DataFrame(rows)
        if df.empty:df=pd.DataFrame(columns=["status"])
        df.to_csv(out/(name+".csv"),index=False)
        if name!="deletions":
            print(name.upper()+"_BEGIN\n"+df.to_csv(index=False)+name.upper()+"_END",flush=True)
    (out/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")
    print("RECEIPT",json.dumps(rec),flush=True)

def photo_inventory(source,d):
    # Schema/availability only: never export identifiers, dates or row values.
    header=list(pd.read_csv(source,nrows=0).columns)
    pat=re.compile(r"photo|head|camera|exif|tilt|view|observer|user_id|quality|date|time|_mad|_sd|sharp|blur|exposure|white_balance|lightness|orientation|outline|chroma|accuracy",re.I)
    cols=[k for k in header if pat.search(k)]
    raw=pd.read_csv(source,usecols=["accepted_key"]+cols,low_memory=False)
    joint=raw.loc[d.index]
    np.testing.assert_array_equal(joint.accepted_key.to_numpy(),d.accepted_key.to_numpy())
    return [dict(column=k,all_nonmissing=int(raw[k].notna().sum()),joint_nonmissing=int(joint[k].notna().sum()),
                all_records=len(raw),joint_records=len(joint)) for k in cols]

def among(source,receipt,out):
    d,prov,taxa,mu,sd,lab=setup(source,receipt)
    z=[(t["z"]-mu)/sd for t in taxa];n=np.array([len(v) for v in z])
    assert (int((n==1).sum()),int((n>=40).sum()))==(36,81)
    clim=[v[:,:5] for v in z]
    g1=D.climate_gram(clim,D.SEEDS[0]);g2=D.climate_gram(clim,D.SEEDS[1])
    C,_,_=D.normalized((g1+g2)/2);C1,_,_=D.normalized(g1);C2,_,_=D.normalized(g2)
    i,j=np.triu_indices(242,1)
    qa=D.validate_climate(clim,C);qa["bank_mean_abs"]=float(np.mean(abs(C1[i,j]-C2[i,j])))
    assert qa["rmse"]<=.03 and qa["bank_mean_abs"]<=.03
    a=[D.hdr(v[:,5:],.25) for v in z];b=[marginal(v) for v in a]
    matrices=[]
    for h in (a,b):
        V=np.array([D.trait_pair(h[u],h[v])[:2] for u,v in zip(i,j)])
        M=np.zeros((242,242,2));M[i,j]=V;M[j,i]=V
        matrices.append(M)
    del a,b
    for m in range(2):
        x=D.corr(C[i,j],matrices[0][i,j,m])
        y,_=N.corrfit(C[i,j],matrices[0][i,j,m],N.nuisance(n,i,j,"count_adjusted"))
        np.testing.assert_allclose([x,y],N.REF[m],atol=1e-8,rtol=0)
    G,rms=A.spatial_kernel(taxa);ref=pd.read_csv(R.REF)
    old=ref[(ref.panel=="global_section_spatial")&(ref.model=="full_covariance")].set_index("metric")
    rows=[];deletions=[];coverage=[]
    for panel,ix in (("all242",np.arange(242)),("ge40_81",np.flatnonzero(n>=40))):
        k=len(ix);ii,jj=np.triu_indices(k,1);u,v=ix[ii],ix[jj];l=lab[ix]
        blocks=np.array(["section:"+s if s!="unmapped" else "taxon:"+str(h) for h,s in enumerate(l)])
        S=A.section_kernel(l);K=[np.eye(k),A.norm_kernel(G[np.ix_(ix,ix)])]+([S] if S is not None else [])
        X,names,drop=A.design(n[ix],ii,jj,C[u,v],rms[u,v],l)
        # Same predictor reference SD across the two sample-support panels.
        cs=float(C[i,j].std());X[:,-1]=(C[u,v]-C[i,j].mean())/cs
        coverage.append(dict(panel=panel,taxa=k,records=int(n[ix].sum()),pairs=len(u),mapped_taxa=int((l!="unmapped").sum()),
            modeled_blocks=len(np.unique(blocks)),dropped_nuisance=";".join(drop),section_covariance=S is not None))
        for dim,M in zip(("three","angle_chroma"),matrices):
            for m,metric in enumerate(METRICS):
                # Same all242 outcome SD within each trait representation.
                # Also report raw-unit slope for comparability across dimensions.
                yy=M[u,v,m];ys=float(M[i,j,m].std());row=dict(panel=panel,traits=dim,metric=metric,taxa=k,pairs=len(u),
                    climate_reference_sd=cs,trait_reference_sd=ys,planned_deletions=len(np.unique(blocks)),gate=False)
                try:
                    assert ys>0
                    y=(yy-M[i,j,m].mean())/ys
                    o=A.fit(A.compress(X,y,ii,jj,k),K);point=float(o["beta"][-1])
                    if panel=="all242" and dim=="three":
                        assert o["gate"]
                        np.testing.assert_allclose(point,old.loc[metric,"beta"],atol=2e-6,rtol=0)
                    row.update(beta_reference=point,raw_slope=point*ys/cs,
                        pp_per_point1=10*point*ys/cs,gate=bool(o["gate"]),boundary=o["boundary"],
                        objective_gap=o["objective_gap"],projected_gradient=o["projected_gradient"])
                    if o["gate"]:
                        vals=R.full_deletion(X,y,ii,jj,k,names,blocks,K,o)
                        valid=int(vals.valid.sum());row["valid_deletions"]=valid
                        if valid==len(vals) and valid>=A.MIN_BLOCKS:
                            lo,hi,_=R.ci(point,vals.beta);row.update(block_lo=lo,block_hi=hi,
                                raw_block_lo=lo*ys/cs,raw_block_hi=hi*ys/cs)
                        vals.insert(0,"metric",metric);vals.insert(0,"traits",dim);vals.insert(0,"panel",panel)
                        deletions.extend(vals.to_dict("records"))
                    row["status"]="conditional_model" if o["gate"] else "numerical_gate_failed"
                except (ValueError,AssertionError,np.linalg.LinAlgError) as e:
                    if panel=="all242" and dim=="three":raise
                    row.update(status=type(e).__name__,gate=False)
                rows.append(row)
                print("AMONG_FIT",json.dumps(row),flush=True)
    assert len(rows)==8
    export(out,dict(support=coverage,models=rows,deletions=deletions,photo_inventory=photo_inventory(source,d)),
        dict(status="R1_MEASUREMENT_AMONG_COMPLETE",source=prov,baseline_replayed=True,climate_numerical=qa,
            planned_rows=8,aggregate_only=True,interpretation="Same original climate and covariates; marginalize outline; >=40 count sensitivity; fixed all242 pair units within trait representation; conditional refit blocks; no biological calibration."))

def both_region_data(t,a,omega,rng):
    h2=[];original=W.weighted_hdr
    def capture(z,w,step):
        h=original(z,w,step);h2.append(marginal(h));return h
    W.weighted_hdr=capture
    try:r=W.region_data(t,a,omega,rng)
    finally:W.weighted_hdr=original
    if r is None:return None
    assert len(h2)==len(a)
    r["Y2"]=np.array([D.trait_pair(h2[u],h2[v])[:2] for u,v in zip(r["i"],r["j"],strict=True)])
    return r

def pooled_sd(seq):
    a=np.mean([v.mean(0) for v in seq],axis=0)
    return np.sqrt(np.mean([(v*v).mean(0) for v in seq],axis=0)-a*a)

def within(source,receipt,out):
    d,prov,taxa,mu,sd,lab=setup(source,receipt)
    fold=F.folds(d[["latitude","longitude"]].to_numpy(float))
    g,_=pd.factorize(d.accepted_key,sort=True)
    omega=W.banks();rng=np.random.default_rng(W.SEED+17)
    eligible=[];data=[];anchors_count=covered=samefold=0
    for k,t0 in enumerate(taxa):
        if len(t0["z"])<W.MIN_TAXON:continue
        t=dict(t0,z=(t0["z"]-mu)/sd);x=t["z"][:,:5];y=t["z"][:,5:]
        a=W.anchors_for_taxon(t["geo"],x,y,y,fold[g==k])
        if len(a)<W.MIN_ANCHORS:continue
        count=len(np.unique(np.concatenate([v["ix"] for v in a])))
        if count<W.MIN_TAXON:continue
        eligible.append(k);anchors_count+=len(a);covered+=count;samefold+=sum(v["fold"]>=0 for v in a)
        r=both_region_data(t,a,omega,rng)
        if r is not None:r["id"]=k;data.append(r)
        if len(eligible)%10==0:print("REGIONAL_SUPPORT",len(eligible),len(data),flush=True)
    assert (len(eligible),anchors_count,covered,samefold,len(data))==(81,4898,49028,4568,79)
    errs=np.concatenate([np.array(r["errors"]) for r in data])
    qa=dict(exact_pairs=len(errs),rmse=float(np.sqrt(np.mean(errs**2))),
        bank_mean_abs=float(sum(r["bank_sum"] for r in data)/sum(r["n_pairs"] for r in data)))
    assert len(errs)>=30 and qa["rmse"]<=.03 and qa["bank_mean_abs"]<=.03
    cx=float(pooled_sd([r["C"] for r in data]));sy=pooled_sd([r["Y"] for r in data])
    ids=[];roster=[];baseline=[[],[]];n_pairs=0
    for r in data:
        try:
            X,_,_=A.rank_design(np.column_stack([r["nuisance"],r["C"]/cx]),
                ["intercept","min_eff","max_eff","geo","min_h","max_h","climate"])
            if len(X)-X.shape[1]<W.MIN_DF:raise ValueError("residual df")
            items=[]
            for m in range(2):
                ds=W.compress_graph(X,r["Y"][:,m]/sy[m],r["i"],r["j"],r["k"])
                hh=[ds["half"]@c@ds["half"].T for c in r["kernels"]]
                A.profile(ds,[],np.empty(0),True);items.append((ds,hh))
            for m in range(2):baseline[m].append(items[m])
            roster.append((r,X));ids.append(r["id"]);n_pairs+=r["n_pairs"]
        except (ValueError,np.linalg.LinAlgError):continue
    assert (len(ids),n_pairs)==(78,103962)
    ids=np.array(ids,int);G,_=A.spatial_kernel([taxa[k] for k in ids])
    sy2=pooled_sd([r["Y2"] for r in data])
    old=pd.read_csv(ROOT/"r1_within_dyadic_distributions/meta_models_log.csv")
    old=old[old.panel=="global"].set_index("metric")
    rows=[];locals=[];comps=[]
    for dim,s in (("three",sy),("angle_chroma",sy2)):
        for m,metric in enumerate(METRICS):
            row=dict(traits=dim,metric=metric,panel="global",taxa=len(ids),pairs=n_pairs,gate=False)
            try:
                assert s[m]>0
                items=baseline[m]
                if dim=="angle_chroma":
                    items=[]
                    for r,X in roster:
                        ds=W.compress_graph(X,r["Y2"][:,m]/s[m],r["i"],r["j"],r["k"])
                        A.profile(ds,[],np.empty(0),True)
                        hh=[ds["half"]@c@ds["half"].T for c in r["kernels"]]
                        items.append((ds,hh))
                log,diag,b,v=W.common_fit(items)
                assert np.isfinite(b).all() and np.isfinite(v).all() and (v>0).all()
                locals.append(dict(traits=dim,metric=metric,taxa=len(ids),mean_slope=float(b.mean()),median_slope=float(np.median(b)),
                    positive_taxa=int((b>0).sum()),negative_taxa=int((b<0).sum()),**diag))
                if not diag["gate"]:
                    row.update(status="local_numerical_gate_failed")
                else:
                    z,c=W.meta_report(b,v,lab[ids],G,None,"global",metric)
                    row.update(z);row["traits"]=dim
                    row["climate_reference_sd"]=cx;row["trait_reference_sd"]=float(s[m])
                    if row.get("gate") and "beta" in row:
                        row["raw_slope"]=float(row["beta"]*s[m]/cx)
                        row["pp_per_point1"]=10*row["raw_slope"]
                        for col in ("block_lo","block_hi","model_lo","model_hi"):
                            if col in row:row["raw_"+col]=float(row[col]*s[m]/cx)
                    for a in c:comps.append(dict(traits=dim,**a))
                if dim=="three":
                    assert row["gate"] and row["status"]=="conditional_model"
                    np.testing.assert_allclose(row["beta"],old.loc[metric,"beta"],atol=2e-6,rtol=0)
                    for key in ("block_lo","block_hi"):
                        if np.isfinite(old.loc[metric,key]):np.testing.assert_allclose(row[key],old.loc[metric,key],atol=2e-6,rtol=0)
            except (ValueError,AssertionError,np.linalg.LinAlgError) as e:
                if dim=="three":raise
                row.update(status=type(e).__name__,gate=False)
            rows.append(row)
            print("WITHIN_FIT",json.dumps(row),flush=True)
    support=dict(candidate_taxa=242,eligible_taxa=81,eligible_anchors=anchors_count,eligible_unique_records=covered,
        graph_supported_taxa=79,common_slope_taxa=len(ids),fitted_pairs=n_pairs,mapped_taxa=int((lab[ids]!="unmapped").sum()),**qa)
    export(out,dict(support=[support],models=rows,local_models=locals,components=comps),
        dict(status="R1_MEASUREMENT_WITHIN_COMPLETE",source=prov,baseline_replayed=True,roster_replayed=True,planned_rows=4,
             aggregate_only=True,interpretation="Same original regional support, both outcomes, fixed climate KDE, all original weights and two-stage covariance; no additional rank-driven selection after marginalization; conditional meta refits only."))

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    p.add_argument("--mode",choices=["among","within"])
    for k in ("source","receipt","out"):p.add_argument("--"+k,type=Path)
    a=p.parse_args();selftest()
    if not a.self_test:{"among":among,"within":within}[a.mode](a.source,a.receipt,a.out)
