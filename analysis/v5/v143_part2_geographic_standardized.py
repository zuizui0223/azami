"""Final B-target bridge: geographically standardized raw climate and trait HDRs.
No original observation is replaced by a cell statistic.
"""
import sys,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter
from analysis.v5 import v143_part2_controlled_aggregation as ag
from analysis.v5 import v143_part2_raw_regional_same_cohort as reg
from analysis.v5 import v143_part2_raw_full_sequence as full
from analysis.v5 import v143_part2_raw_observations as raw
from analysis.v5 import phenotype_continuous_enrichment as n
from analysis.v5 import part2_matched_continuous as r

OUT=r.ROOT/"part2_geographic_standardized"
M=12000
S=1500
B=199
SEED=20261208
SPACES=("climate5","climate3","trait3")
EXPECTED={"Cirsium arvense":(30390,10182,5),"Cirsium vulgare":(30540,13536,1)}

def cell_weights(f,grain):
    ix=ag.cell_ids(f,grain)
    count=np.bincount(ix)
    w=1/(len(count)*count[ix])
    np.testing.assert_allclose(np.bincount(ix,weights=w),np.ones(len(count))/len(count),atol=1e-10)
    assert np.isclose(w.sum(),1)
    return w

def group_weight(f,mask,grain):
    w=np.zeros(len(f));w[mask]=cell_weights(f.loc[mask],grain)
    return w

def pca_density(tr,edges,env,occ,w):
    def hist(frame,weight):
        u=tr(frame)
        return np.histogram2d(u[:,0],u[:,1],bins=edges,weights=weight/weight.sum())[0]
    a=gaussian_filter(hist(env,env._area_weight.to_numpy(float)),1.5,mode="constant")
    z=hist(occ,w);assert z.sum()>=.8
    z=gaussian_filter(z,1.5,mode="constant")
    floor=max(a.max()*.0001,1e-12)
    z/=np.maximum(a,floor);z[a<floor]=0
    assert z.sum()>0
    return z/z.sum()

def paired_plans(sn,si,groups,seed,enable):
    a,b=raw.block(sn),raw.block(si);plans={};support=[]
    for (kind,name),mask in groups.items():
        if name not in ("all","south"):continue
        na,nb=len(np.unique(a)),len(np.unique(b[mask]))
        eligible=enable and min(na,nb)>=8
        support.append(dict(group_type=kind,group=name,native_blocks=na,comparison_blocks=nb,
            planned=B if eligible else 0,status="attempted" if eligible else "descriptive_only"))
        if eligible:
            ids=np.union1d(a,b[mask])
            rng=np.random.default_rng(seed+int(name=="south"))
            plans[(kind,name)]=(ids,rng.multinomial(len(ids),np.ones(len(ids))/len(ids),size=B))
    return plans,support

def geom(sp,definition,grain,space,a,b,sn,si,lab,groups,plans,out,seed):
    rng=np.random.default_rng(seed)
    wa=cell_weights(sn,grain);w_all=cell_weights(si,grain)
    part=[ix for ix in reg.strata(si,lab) if len(ix)>=20]
    pw=[w_all]
    q=[a[rng.choice(len(a),M,p=wa)],b[rng.choice(len(b),M,p=w_all)]]
    for ix in part:
        mask=np.zeros(len(b),bool);mask[ix]=True
        w=group_weight(si,mask,grain)
        pw.append(w);q.append(b[rng.choice(len(b),S,p=w)])
    q=np.vstack(q);q+=rng.normal(0,full.H,q.shape)
    npart=len(pw);proposal_counts=np.array([M]+[S]*len(part))
    supported=[k for k,m in groups.items() if m.sum()>=20]
    cw=[group_weight(si,groups[k],grain) for k in supported]
    ids=np.union1d(raw.block(sn),raw.block(si))
    ad,am=full.kernel_blocks(q,a,wa[:,None],raw.block(sn),ids)
    bd,bm=full.kernel_blocks(q,b,np.column_stack(pw+cw),raw.block(si),ids)
    A=ad[:, :, 0].sum(1);C=bd.sum(1)
    p=(M*A+C[:,:npart]@proposal_counts)/len(q)
    assert (p>0).all()
    meta=dict(species=sp,definition=definition,grain=grain,space=space,
              native_records=len(a),native_cells=len(np.unique(ag.cell_ids(sn,grain))),
              native_blocks=len(np.unique(raw.block(sn))),proposal_points=len(q))
    for k,m in groups.items():
        row=dict(**meta,group_type=k[0],group=k[1],comparison_records=int(m.sum()),
                 comparison_blocks=len(np.unique(raw.block(si)[m])),
                 comparison_cells=len(np.unique(ag.cell_ids(si.loc[m],grain))) if m.any() else 0)
        if k not in supported:
            out["geometry"].append(dict(**row,status="insufficient_records"));continue
        j=npart+supported.index(k);D=C[:,j]
        z=full.geom_stats(A,D,p)
        status="low_mc_ess" if min(z["native_volume_ess"],z["comparison_volume_ess"])<100 else ("sparse_spatial" if row["comparison_blocks"]<3 else "descriptive")
        out["geometry"].append(dict(**row,**z,status=status))
        for i in (0,1):
            ix=np.arange(i,len(q),2);h=full.geom_stats(A[ix],D[ix],p[ix])
            out["halves"].append(dict(**row,half=i+1,shared_fraction=h["shared_fraction"],
                volume_ratio=h["volume_ratio"],native_mass=h["native_mass"],comparison_mass=h["comparison_mass"]))
        if k in plans:
            blockids,draws=plans[k];ix=np.searchsorted(ids,blockids)
            for draw,v in enumerate(draws):
                ma=am[ix,0]@v;mb=bm[ix,j]@v
                if min(ma,mb)<=0:continue
                aa=ad[:,ix,0]@v/ma;bb=bd[:,ix,j]@v/mb
                s=full.geom_stats(aa,bb,p)
                if min(s["native_volume_ess"],s["comparison_volume_ess"])<100:continue
                out["bootstrap"].append(dict(species=sp,definition=definition,grain=grain,
                    group_type=k[0],group=k[1],space=space,draw=draw+1,shared_fraction=s["shared_fraction"]))
    print(sp,definition,grain,space,"complete",flush=True)

def run_scenario(sp,definition,grain,lab,sn,si,coords,out,index,scenario):
    groups={(kind,name):m&(lab==1) for (kind,name),m in raw.masks(si).items()}
    # Destination/north summaries only for the fixed raw 1-degree case.
    if definition!="raw_core95" or grain!="degree1":
        groups={k:v for k,v in groups.items() if k[1] in ("all","south")}
    plans,support=paired_plans(sn,si,groups,SEED+100*index+scenario,definition=="raw_core95" and grain=="degree1")
    for z in support:out["bootstrap_support"].append(dict(species=sp,definition=definition,grain=grain,**z))
    for j,(a,b) in enumerate(coords):
        geom(sp,definition,grain,SPACES[j],a,b,sn,si,lab,groups,plans,out,SEED+1000*index+100*scenario+j)

def species(sp,f,env,ref_ids,out,index):
    cf=f.dropna(subset=list(r.AXES));sn0,si0=[cf.loc[cf.range_state==k] for k in r.RANGES]
    en=env[env._range=="native"];ei=env[env._range=="introduced"]
    rn,ri=[cf.loc[(cf.range_state==k)&cf.obs_id.isin(ref_ids)] for k in r.RANGES]
    tr,edges,oldnat,oldinv=n._pca_env_2d(en,ei,rn,ri,return_grid=True)
    np.testing.assert_allclose(1-abs(oldnat-oldinv).sum()/2,full.OLD_D[sp],atol=1e-5)
    nat,inv=full.raw_pca(tr,edges,en,ei,sn0,si0)["records"]
    sn,si=[raw.eligible(f.loc[f.range_state==k]) for k in r.RANGES]
    assert (len(sn),len(si))==full.COUNTS[sp]
    lab=full.labels(si,tr,edges,nat,inv,"core95")
    assert tuple(int((lab==k).sum()) for k in (0,1,-1))==EXPECTED[sp]
    a,b=full.zscale(sn[list(r.AXES)].to_numpy(float),si[list(r.AXES)].to_numpy(float))
    pa,pb,expl=reg.pca3(a,b)
    ta,tb=full.zscale(sn[raw.cols()].to_numpy(float),si[raw.cols()].to_numpy(float))
    coords=((a,b),(pa,pb),(ta,tb))
    def pca_row(definition,grain,na,iv,ll):
        out["pca"].append(dict(species=sp,definition=definition,grain=grain,native_climate_records=len(sn0),
            introduced_climate_records=len(si0),schoener_d=1-abs(na-iv).sum()/2,
            novel_density_mass=iv[~n._probability_content(na,.95)].sum(),
            analogous_records=int((ll==0).sum()),novel_records=int((ll==1).sum()),outside_records=int((ll==-1).sum()),
            climate3_explained_variance=expl))
    pca_row("raw_core95","records",nat,inv,lab)
    run_scenario(sp,"raw_core95","degree1",lab,sn,si,coords,out,index,0)
    run_scenario(sp,"raw_core95","area100km",lab,sn,si,coords,out,index,1)
    bn=pca_density(tr,edges,en,sn0,cell_weights(sn0,"degree1"))
    bi=pca_density(tr,edges,ei,si0,cell_weights(si0,"degree1"))
    bl=full.labels(si,tr,edges,bn,bi,"core95")
    pca_row("geographic_core95","degree1",bn,bi,bl)
    run_scenario(sp,"geographic_core95","degree1",bl,sn,si,coords,out,index,2)
    ag.local(sp,"geographic_core95",sn,si,bl,out)

def summarize(out):
    d=pd.DataFrame(out["geometry"]);keys=["species","definition","grain","group_type","group"]
    for key,x in d.groupby(keys,sort=False):
        z=x.set_index("space");assert set(z.index)==set(SPACES)
        row=dict(zip(keys,key));row.update(records=int(z.comparison_records.iloc[0]),blocks=int(z.comparison_blocks.iloc[0]))
        assert z.comparison_records.nunique()==1
        for k in SPACES:row[k+"_status"]=z.loc[k,"status"]
        if set(z.status).issubset({"descriptive","sparse_spatial"}):
            for k in SPACES:row[k+"_share"]=z.loc[k,"shared_fraction"]
            for k in ("climate5","climate3"):row["trait_minus_"+k]=row["trait3_share"]-row[k+"_share"]
        out["contrasts"].append(row)
    b=pd.DataFrame(out["bootstrap"])
    for z in out["bootstrap_support"]:
        row=z.copy()
        if z["status"]=="attempted":
            g=b
            for k in keys:g=g[g[k]==z[k]]
            p=g.pivot(index="draw",columns="space",values="shared_fraction").dropna()
            row.update(valid=len(p),status="conditional_interval" if len(p)>=190 else "insufficient_valid_draws")
            if len(p)>=190:
                for k in SPACES:row[k+"_lo"],row[k+"_hi"]=np.quantile(p[k],[.0125,.9875])
                for k in ("climate5","climate3"):
                    row["trait_minus_"+k+"_lo"],row["trait_minus_"+k+"_hi"]=np.quantile(p["trait3"]-p[k],[.0125,.9875])
        out["intervals"].append(row)

def self_test():
    global M,S
    rng=np.random.default_rng(15)
    sn=pd.DataFrame(dict(latitude=np.repeat([40.1,41.1],30),longitude=np.repeat([1.1,2.1],30),user_id=np.arange(60).astype(str)))
    si=pd.DataFrame(dict(latitude=np.repeat([-33.1,-34.1],30),longitude=np.repeat([145.1,146.1],30),user_id=np.arange(60).astype(str)))
    lab=np.tile([0,1],30);a=rng.normal(size=(60,3));b=rng.normal(size=(60,3))
    w=cell_weights(sn,"degree1");np.testing.assert_allclose(w,1/60)
    mask=lab==1;np.testing.assert_allclose(group_weight(si,mask,"degree1")[mask],1/30)
    out={k:[] for k in ("geometry","halves","bootstrap")}
    om,os=M,S;M,S=1000,500
    try:
        groups={("pooled","all"):mask,("hemisphere","south"):mask,("destination","empty"):np.zeros(60,bool)}
        geom("synthetic","raw_core95","degree1","trait3",a,b,sn,si,lab,groups,{},out,16)
        d=pd.DataFrame(out["geometry"]);g=d[d.status!="insufficient_records"]
        assert len(d)==3 and len(g)==2 and g.native_cutoff.nunique()==1
        np.testing.assert_allclose(g.shared_fraction.iloc[0],g.shared_fraction.iloc[1])
    finally:M,S=om,os
    print("equal-cell weight, actual proposal integration and native-cutoff invariance checks passed")

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    auth=r.authority_source((r.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(r.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild["_cell"]=r.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=r.background_mesh(auth)
    wild,land,_=r.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=r.ROOT/"private/rasters")
    measured=r.load_three_axis(r.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[c for c in measured if c!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    out={k:[] for k in ("pca","geometry","halves","bootstrap","bootstrap_support","contrasts","intervals","local")}
    for i,(sp,f) in enumerate(wild.groupby("taxon_name",sort=True)):
        env,_=n._background_species_audit(auth,land.dropna(subset=list(n.VARIABLES)),sp,land)
        species(sp,f.sort_values("obs_id",kind="stable"),env,ref_ids,out,i)
    summarize(out)
    for k,rows in out.items():pd.DataFrame(rows).to_csv(OUT/(k+".csv"),index=False)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",aggregate_only=True,
        target="equal occupied-cell mass; full original observations",primary="fixed raw_core95 degree1",
        sensitivities=["fixed raw_core95 area100km","geographic_core95 degree1"],new_p_values=0,
        h=full.H,q=full.Q,paired_draws=B),indent=2)+"\n")
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
