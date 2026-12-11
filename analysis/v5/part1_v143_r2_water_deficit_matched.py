"""One-record missingness continuation, preserving the original stopped run."""
from analysis.v5.part1_v143_r2_water_deficit import (
    argparse,gc,hashlib,io,json,Path,ZipFile,np,pd,norm,X,C,H,S,B,h,
    AXES,TRAITS,PR267_SHA,load_prior,date_column,monthly,deficit,
    selftest,projection,bootstrap,qinterval,augment
)

COVERAGE_SHA="7c7b8fbf0bdf82a758aa0b876fcac6f84102fad52fda7e42664c12723c4f15ce"

def load_coverage(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==COVERAGE_SHA
    with ZipFile(path) as z:
        assert z.testzip() is None
        rec=json.loads(z.read("receipt.json"))
        assert rec["status"]=="FULL_SUPPORT_INCOMPLETE"
        return pd.read_csv(z.open("coverage.csv"),dtype={"grain":str}),json.loads(z.read("climate_receipt.json"))

def check_climate(new,old):
    assert len(new["layers"])==len(old["layers"])==24
    for a,b in zip(new["layers"],old["layers"],strict=True):
        for k in ("variable","month","download_sha256","scale","offset","n_finite_extracted"):
            assert a[k]==b[k],(a["variable"],a["month"],k)
        assert a["tags"]["variable_unit"]==b["tags"]["variable_unit"]=="kg m-2 month-1"
    print("PASS all 24 source raster hashes, coverage and units from stopped run",flush=True)

def make_taxa(z):
    taxa=h.eligible_taxa(z)
    for t,(key,g) in zip(taxa,z.groupby("accepted_key",sort=True),strict=True):
        assert t["taxon"]==str(key)
        t["x"]=np.column_stack([t["x"],g[["_z6","_z7"]].to_numpy()])
        t["geo"]=g[["latitude","longitude"]].to_numpy()
        t["deficit"]=g["_z8"].to_numpy()
    return taxa

def compare_graphs(old,new):
    assert [t["taxon"] for t in old]==[t["taxon"] for t in new]
    assert [len(t["x"]) for t in old]==[len(t["x"]) for t in new]
    rng=np.random.default_rng(20261109)
    changed=0
    for _ in range(24):
        ix=[rng.choice(len(t["x"]),8,replace=False) for t in old]
        graph=[]
        for taxa in (old,new):
            x=np.stack([t["x"][p] for t,p in zip(taxa,ix,strict=True)])
            y=np.stack([t["y"][p] for t,p in zip(taxa,ix,strict=True)])
            pair,s=h.matched_pairs(x,y,np.array([t["sector"] for t in taxa]),C.THRESH)
            assert s["status"]=="qualified"
            graph.append(set(zip(pair["i"].tolist(),pair["j"].tolist())))
        changed+=int(graph[0]!=graph[1])
    return changed

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--self-test",action="store_true")
    for k in ("source","receipt","metadata","prior","coverage-prior","climate-dir","out"):
        ap.add_argument("--"+k,type=Path)
    a=ap.parse_args();selftest()
    if a.self_test:return
    assert all(getattr(a,k) is not None for k in ("source","receipt","metadata","prior","coverage_prior","climate_dir","out"))
    prior,prior_cov=load_prior(a.prior)
    old_coverage,old_climate=load_coverage(a.coverage_prior)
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
    dates=pd.to_datetime(date_column(frame,a.metadata),format="mixed",errors="coerce",utc=True)
    month=dates.dt.month.to_numpy(float)
    vals,clim=monthly(frame,a.climate_dir)
    check_climate(clim,old_climate)
    d["water_deficit"]=deficit(month,vals["pr"],vals["pet"])
    valid=np.isfinite(d.water_deficit)
    coverage=[dict(grain="all_original",records=len(d),valid_records=int(valid.sum()),
        dated_records=int(np.isfinite(month).sum()),taxa=d.accepted_key.nunique(),
        valid_taxa=d.loc[valid,"accepted_key"].nunique())]
    for deg in (1,5):
        c,_=C.geo_aggregate(d,deg,C.EXTRA)
        keys=c[["accepted_key","_latcell","_loncell"]]
        t=d.assign(_latcell=np.floor((d.latitude+90)/deg).astype(int),_loncell=np.floor((d.longitude+180)/deg).astype(int))
        s=t.merge(keys,on=["accepted_key","_latcell","_loncell"],how="inner",validate="many_to_one")
        good=s[np.isfinite(s.water_deficit)]
        coverage.append(dict(grain=deg,records=len(s),valid_records=len(good),taxa=c.accepted_key.nunique(),
            valid_taxa=good.accepted_key.nunique(),cells=len(c),
            cells_with_valid=good.groupby(["accepted_key","_latcell","_loncell"]).ngroups))
    a.out.mkdir(parents=True,exist_ok=False)
    pd.DataFrame(coverage).to_csv(a.out/"coverage.csv",index=False)
    (a.out/"climate_receipt.json").write_text(json.dumps(clim,indent=2)+"\n")
    print("COVERAGE",coverage,flush=True)
    pd.testing.assert_frame_equal(pd.DataFrame(coverage).astype({"grain":str}),old_coverage,check_dtype=False)
    assert len(d)-int(valid.sum())==1 and d.loc[valid,"accepted_key"].nunique()==242
    complete=d.loc[valid].copy()
    del vals,frame;gc.collect()
    diag=pd.read_csv(io.StringIO(X.DIAG_CSV)).set_index(["degrees","trait"])
    mp0=pd.read_csv(S.MAP);assert len(mp0)==174 and mp0.species.is_unique
    mp=dict(zip(mp0.species,mp0.scheme+":"+mp0.section))
    rows=[];changes=[];support=[];covrows=[];climrows=[]
    crit=norm.ppf(.975)
    for deg in (1,5):
        full,_=C.geo_aggregate(d,deg,(*C.EXTRA,"water_deficit"))
        cc,_=C.geo_aggregate(complete,deg,(*C.EXTRA,"water_deficit"))
        keys0=["accepted_key","_latcell","_loncell"]
        pd.testing.assert_frame_equal(full[keys0].reset_index(drop=True),cc[keys0].reset_index(drop=True))
        assert np.isfinite(full.water_deficit).all() and np.isfinite(cc.water_deficit).all()
        np.testing.assert_allclose(full.water_deficit,cc.water_deficit,rtol=0,atol=0)
        z0,sc=C.standardise_cells(full,(*C.EXTRA,"water_deficit"))
        numeric=list(sc["global_mean"])
        original_taxa=make_taxa(z0)
        for variant,c in (("original_cells",full),("complete_case",cc)):
            z=c.copy()
            for j,axis in enumerate(numeric):
                z["_z"+str(j)]=(z[axis].to_numpy(float)-sc["global_mean"][axis])/sc["global_sd"][axis]
            if variant=="original_cells":
                np.testing.assert_allclose(z[["_z"+str(j) for j in range(9)]],z0[["_z"+str(j) for j in range(9)]],atol=1e-12,rtol=1e-12)
            changed_medians=int(np.any(full[numeric].to_numpy()!=c[numeric].to_numpy(),axis=1).sum())
            changed_geo=int(np.any(full[["latitude","longitude"]].to_numpy()!=c[["latitude","longitude"]].to_numpy(),axis=1).sum())
            taxa=h.eligible_taxa(z);keys=[]
            for t,(k,g) in zip(taxa,z.groupby("accepted_key",sort=True),strict=True):
                assert t["taxon"]==str(k);keys.append(k)
                t["x"]=np.column_stack([t["x"],g[["_z6","_z7"]].to_numpy()])
                t["geo"]=g[["latitude","longitude"]].to_numpy()
                t["deficit"]=g["_z8"].to_numpy()
            assert (len(taxa),len(z),int(c.n_photos.sum()))==(C.EXPECTED[deg][0],C.EXPECTED[deg][1],C.EXPECTED[deg][2]-(variant=="complete_case"))
            graph_changes=compare_graphs(original_taxa,taxa)
            b6,L6,s6=X.projection6(taxa,True)
            b7,L7,A,s7=projection(taxa,True)
            for k in ("qualified_draws","mean_pairs_per_draw","represented_taxa"):assert s6[k]==s7[k]
            lab=C.resolve(raw,keys,mp);assert int((lab!="unmapped").sum())=={1:53,5:29}[deg]
            boot=bootstrap(taxa,deg)
            for j,b in enumerate((b6,b7)):np.testing.assert_allclose(boot["point"][j][0],b,atol=1e-10)
            intervals={};valid_counts={};deltas={}
            for mode in ("taxon","crossed"):
                q6,q7=boot[mode]
                for j,arr in enumerate((q6,q7)):
                    intervals[mode,j],valid_counts[f"{mode}_{6+j}"]=qinterval(arr)
                deltas[mode],valid_counts[f"{mode}_paired"]=qinterval(q7[:,:6]-q6)
            joint=[np.vstack((u,v)) for u,v in zip(L6,L7,strict=True)]
            support.append(dict(variant=variant,degrees=deg,changed_median_cells=changed_medians,changed_geo_cells=changed_geo,graph_changed_draws=graph_changes,taxa=len(taxa),cells=len(z),records=int(c.n_photos.sum()),
                deficit_mean=sc["global_mean"]["water_deficit"],deficit_sd=sc["global_sd"]["water_deficit"],
                deficit_cell_zero_fraction=float((c.water_deficit==0).mean()),**s7,**valid_counts))
            xx=np.vstack([augment(t) for t in taxa])
            w=np.concatenate([np.full(len(t["x"]),1/(len(taxa)*len(t["x"]))) for t in taxa])
            xc=xx-w@xx;v=(xc*w[:,None]).T@xc
            for j,axis in enumerate(AXES[:-1]):
                climrows.append(dict(variant=variant,degrees=deg,axis=axis,
                    equal_taxon_correlation=float(v[j,6]/np.sqrt(v[j,j]*v[6,6])),
                    projected_within_correlation=float(A[j,6]/np.sqrt(A[j,j]*A[6,6]))))
            for k,trait in enumerate(TRAITS):
                q=diag.loc[(deg,trait)];assert bool(q.converged)
                nug=float(q.estimated_nugget)
                vv=q[["taxon_intercept_variance","taxon_slope_variance","section_intercept_variance","section_slope_variance","spatial_gp_nominal_variance"]].to_numpy(float)
                theta=np.log(np.r_[vv/nug,float(q.fitted_gp_scale_km)])
                seed=20261208+10000*k
                T=H.prepare([dict(z=np.column_stack((t["x"],t["y"][:,k])),geo=t["geo"]) for t in taxa],lab,seed,H.M)
                cv,parts=X.covariance(T,joint,theta,nug,seed)
                old=prior_cov[(prior_cov.degrees==deg)&(prior_cov.trait==trait)].pivot(index="i",columns="j",values="cov").to_numpy()[5:,5:]
                if variant=="original_cells":
                    np.testing.assert_allclose(cv[:6,:6],old,atol=1e-8,rtol=1e-7)
                for model,j,bb,start,axes in (("M1_product",0,b6,0,AXES[:6]),("M4_water_deficit",1,b7,6,AXES)):
                    for i,axis in enumerate(axes):
                        idx=start+i;b=float(bb[i,k]);se,lo,hi=X.interval(b,cv[idx,idx],crit)
                        tlo,thi=intervals["taxon",j][:,i,k];clo,chi=intervals["crossed",j][:,i,k]
                        if j==0 and variant=="original_cells":
                            ref=prior.loc[(deg,trait,axis)]
                            np.testing.assert_allclose([b,se,lo,hi,tlo,thi,clo,chi],
                                ref[["beta","conditional_model_se","conditional_model_lo","conditional_model_hi","prior_taxon_lo","prior_taxon_hi","prior_crossed_lo","prior_crossed_hi"]].to_numpy(float),atol=1e-8,rtol=1e-7)
                        rows.append(dict(variant=variant,degrees=deg,trait=trait,model=model,axis=axis,beta=b,
                            conditional_model_se=se,conditional_model_lo=lo,conditional_model_hi=hi,
                            nominal_p=float(2*norm.sf(abs(b/se))) if se>0 else np.nan,
                            taxon_lo=tlo,taxon_hi=thi,crossed_lo=clo,crossed_hi=chi,
                            primary=(variant=="original_cells" and j==1 and i==6 and trait=="chroma" and deg==1)))
                for i,axis in enumerate(AXES[:6]):
                    u=np.zeros(13);u[i]=-1;u[6+i]=1
                    delta=float(b7[i,k]-b6[i,k]);se,lo,hi=X.interval(delta,u@cv@u,crit)
                    tlo,thi=deltas["taxon"][:,i,k];clo,chi=deltas["crossed"][:,i,k]
                    changes.append(dict(variant=variant,degrees=deg,trait=trait,axis=axis,beta_change=delta,
                        se=se,lo=lo,hi=hi,taxon_lo=tlo,taxon_hi=thi,crossed_lo=clo,crossed_hi=chi))
                for i in range(13):
                    for j in range(13):covrows.append(dict(variant=variant,degrees=deg,trait=trait,i=i,j=j,cov=float(cv[i,j])))
                del T;gc.collect()
            print("PASS six/seven-column comparison",deg,variant,"graph changes",graph_changes,flush=True)
    assert len(rows)==156 and len(changes)==72 and len(support)==4 and len(covrows)==2028 and len(climrows)==24
    for name,tab in (("coefficients",rows),("paired_changes",changes),("support",support),("joint_covariance",covrows),("climate_structure",climrows)):
        pd.DataFrame(tab).to_csv(a.out/(name+".csv"),index=False)
    (a.out/"receipt.json").write_text(json.dumps(dict(status="V143_R2_WATER_DEFICIT_MATCHED_COMPLETE",source=prov,
        original_six_predictor_replays=36,prior_sha256=PR267_SHA,coverage_sha256=COVERAGE_SHA,missing_records=1,variants=["original_cells","complete_case"],
        limitations="Original cell support: one observation unavailable for D3 only; complete-case sensitivity removes the same observation from all medians. No imputation. Both use original scales and fixed covariance; complete-case climate matching uses the same eligibility algorithm, not necessarily the same graph. Monthly normals, not actual water stress. No causal or independent replication claim."),indent=2)+"\n")
    print(pd.DataFrame(rows).query("axis=='climatic_water_deficit_3m'").to_csv(index=False),flush=True)

if __name__=="__main__":main()
