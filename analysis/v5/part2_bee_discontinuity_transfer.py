"""Fixed new-source prediction test: climate-matched native donors + bee turnover.
No target outcome fitting or row-level exports. See fixed 20261210 design."""
import hashlib,io,json,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import requests
import geopandas as gp
import shapely
from shapely.strtree import STRtree
from Bio import Phylo
from scipy.spatial.distance import cdist
from scipy.special import logsumexp
from analysis.v5 import part2_natural_control_audit as C
from analysis.v5 import v19_resolve_context as ECO
from analysis.v5.part2_bee_bioregion_inventory import EXPECTED
R,F,A,N,P=C.R,C.F,C.A,C.N,C.P
ROOT=A.ROOT/"private/bee_discontinuity"
OUT=A.ROOT/"part2_bee_discontinuity_transfer"
MODELS=("climate","climate_geo","climate_geo_biome","climate_geo_bee_tax","climate_geo_bee_phylo")
EVENTS=C.ENDPOINTS
LOW=EVENTS.index("chroma_low")
SEED=20261210

def receipt(name,x):
    (OUT/(name+".json")).write_text(json.dumps(x,indent=2)+"\n")

def source():
    ROOT.mkdir(parents=True,exist_ok=True)
    r=requests.get("https://zenodo.org/api/records/20525240",timeout=(30,120));r.raise_for_status()
    j=r.json();assert "bee bioregions" in j["metadata"]["title"].lower()
    by={f["key"]:f for f in j["files"]};rec=[]
    for name in ("data.zip","Hexgon_shapefile.zip"):
        md5,size=EXPECTED[name];f=by[name]
        assert f["checksum"]=="md5:"+md5 and f["size"]==size
        p=ROOT/name;h=hashlib.md5()
        # The public-source preflight precedes private restoration. On the
        # same runner reuse only the exact verified archive bytes.
        if p.exists():
            with p.open("rb") as o:
                for b in iter(lambda:o.read(1024*1024),b""):h.update(b)
        else:
            with requests.get(f["links"]["self"],stream=True,timeout=(30,180)) as q:
                q.raise_for_status()
                with p.open("wb") as o:
                    for b in q.iter_content(1024*1024):h.update(b);o.write(b)
        assert p.stat().st_size==size and h.hexdigest()==md5
        with zipfile.ZipFile(p) as z:assert z.testzip() is None
        rec.append(dict(file=name,md5=md5,bytes=size,crc="PASS"))
    receipt("bee_source",dict(status="VERIFIED",doi=j["doi"],assets=rec))
    with zipfile.ZipFile(ROOT/"data.zip") as z:
        pa=pd.read_csv(z.open("data/bee_presence_only_matrix_15deg.csv"),dtype=str,keep_default_na=False)
        tree=Phylo.read(io.StringIO(z.read("data/BEE_mat7_fulltree_tplo35_sf20lp.nwk").decode()),"newick")
    assert {"siteid","species"}<=set(pa.columns)
    with zipfile.ZipFile(ROOT/"Hexgon_shapefile.zip") as z:
        for s in (".shp",".shx",".dbf",".prj"):
            (ROOT/("hexgrid"+s)).write_bytes(z.read("Hexgon_shapefile/hexgrid"+s))
    grid=gp.read_file(ROOT/"hexgrid.shp")
    assert grid.crs is not None and "siteid" in grid
    grid["siteid"]=grid.siteid.astype(str)
    assert grid.siteid.is_unique and set(pa.siteid)<=set(grid.siteid)
    assert pa.siteid.ne("").all() and pa.species.ne("").all()
    tips=tree.get_terminals()
    for t in tips:t.name=" ".join(str(t.name).split("_")[:2])
    names=[t.name for t in tips]
    # The pinned published deposit, independently verified in failed run
    # 48341343640, contains 3379 tree/PA intersecting names, not the 3370
    # species described in the article. The author script first screens
    # cells at >=5 species, then at >5. Audit both stages without imposing
    # the article's reported total or removing any taxa by name.
    raw_shared=sorted(set(names)&set(pa.species))
    pr0=pa.loc[pa.species.isin(raw_shared),["siteid","species"]].drop_duplicates()
    counts=pr0.groupby("siteid").species.nunique()
    valid5=set(counts[counts>=5].index)
    valid=set(counts[counts>=6].index)
    pr5=pr0.loc[pr0.siteid.isin(valid5)]
    pr=pr0.loc[pr0.siteid.isin(valid)].copy()
    shared=sorted(set(pr.species))
    meta=dict(status="PENDING_VALIDATION",raw_PA_rows=len(pa),raw_PA_species=int(pa.species.nunique()),
              tree_tips=len(tips),raw_tree_PA_intersection=len(raw_shared),
              unique_PA_rows_before_grid_filter=len(pr0),hexes_ge5=len(valid5),
              species_ge5=int(pr5.species.nunique()),valid_hexes=len(valid),
              shared_species=len(shared),unique_PA_rows=len(pr),
              taxa_lost_in_ge5_filter=sorted(set(raw_shared)-set(pr5.species)),
              taxa_lost_in_gt5_filter=sorted(set(pr5.species)-set(shared)),
              published_species_count=3370,
              final_minus_published_count=len(shared)-3370,
              duplicate_shared_tip_names=len([s for s in raw_shared if names.count(s)>1]),
              grid_rows=len(grid),grid_crs=str(grid.crs),
              inclusion_rule="all unique tree-matched species occurring in >=6-species hexagons; no paper-total targeting",
              source_identity="byte-identical Zenodo 20525240; previously audited 48341343640")
    receipt("bee_schema",meta)
    assert (len(pa),int(pa.species.nunique()),len(tips),len(raw_shared),
            len(pr0),len(valid),len(grid))==(396703,11594,4586,3379,172362,2647,10242),("PINNED_DEPOSIT_DRIFT",meta)
    assert meta["duplicate_shared_tip_names"]==0
    assert len(shared)>0 and set(shared)<=set(raw_shared)
    assert (pr.groupby("siteid").species.nunique()>=6).all()
    meta["status"]="VERIFIED"
    receipt("bee_schema",meta)
    grid=grid.loc[grid.siteid.isin(valid),["siteid","geometry"]].reset_index(drop=True)
    grid["geometry"]=shapely.make_valid(grid.geometry.to_numpy())
    assert not grid.geometry.isna().any() and not grid.geometry.is_empty.any()
    print("Verified shared bee grid",meta,flush=True)
    return grid,pr,tree,shared

def assign(grid,frame):
    geom=grid.geometry.to_numpy();tree=STRtree(geom)
    ids=grid.siteid.to_numpy();ans=np.full(len(frame),"",object)
    for j in range(0,len(frame),10000):
        f=frame.iloc[j:j+10000]
        pts=gp.GeoSeries(gp.points_from_xy(f.longitude,f.latitude),crs=4326).to_crs(grid.crs)
        a,b=tree.query(pts.to_numpy(),predicate="within")
        if len(a):
            u,inv,cnt=np.unique(a,return_inverse=True,return_counts=True)
            one=cnt[inv]==1
            ans[j+a[one]]=ids[b[one]]
    return ans

def dissimilarity(mat,length=None):
    mat=np.asarray(mat)
    if length is None:length=np.ones(mat.shape[1])
    q=mat.astype(float)*np.sqrt(np.asarray(length,float))[None,:]
    total=np.sum(q*q,axis=1)
    assert (total>0).all()
    common=q@q.T
    sim=np.clip(1-common/np.minimum.outer(total,total),0,1)
    sor=np.clip(1-2*common/(total[:,None]+total[None,:]),0,1)
    for x in (sim,sor):
        np.testing.assert_allclose(x,x.T,atol=1e-9)
        np.testing.assert_allclose(np.diag(x),0,atol=1e-9)
        np.fill_diagonal(x,0)
    return sim,sor,total

def distances(pr,tree,shared,sites):
    # Use the same taxon universe for species and branch turnover.
    row={s:i for i,s in enumerate(sites)};col={s:i for i,s in enumerate(shared)}
    p=pr.loc[pr.siteid.isin(row)]
    m=np.zeros((len(sites),len(shared)),bool)
    m[p.siteid.map(row).to_numpy(int),p.species.map(col).to_numpy(int)]=True
    assert (m.sum(1)>=6).all()
    cols=[];lens=[];memo={};nshared=len(shared)
    for node in tree.find_clades(order="postorder"):
        if node.is_terminal():
            k=col.get(node.name);n=int(k is not None)
            v=m[:,k].copy() if n else np.zeros(len(sites),bool)
        else:
            kids=[memo.pop(k) for k in node.clades];n=sum(k[0] for k in kids)
            v=np.logical_or.reduce([k[1] for k in kids])
        memo[node]=(n,v)
        # Exclude root and the stem above MRCA of the retained species.
        if node is tree.root or n in (0,nshared):continue
        l=float(node.branch_length or 0.)
        assert np.isfinite(l) and l>=0
        if l>0 and v.any():cols.append(v);lens.append(l)
    assert memo[tree.root][0]==nshared and len(cols)>0
    a,b,rich=dissimilarity(m);c,d,pd0=dissimilarity(np.column_stack(cols),lens)
    receipt("bee_distance",dict(sites=len(sites),branches=len(cols),shared_species=nshared,
        taxonomic_simpson_range=[float(a.min()),float(a.max())],
        phylogenetic_simpson_range=[float(c.min()),float(c.max())],
        branch_length_rule="consensus tree; matched species; no stem/root; branch present if any retained descendant",
        min_richness=float(rich.min()),max_richness=float(rich.max())))
    return (a,b,c,d,rich,pd0),row

def estimate(v,blocks,g,users,observer,seed):
    v=np.asarray(v,float);assert np.isfinite(v).all()
    b,ib=np.unique(blocks,return_inverse=True);w=np.zeros(len(v))
    for s in np.unique(g):
        i=np.flatnonzero(g==s);w[i]=C.E.weights(users[i]) if observer else 1/len(i)
    den=np.bincount(ib,weights=w);num=np.bincount(ib,weights=w*v)
    pt=float(num.sum()/den.sum());lo=hi=np.nan
    if len(v)>=20 and len(b)>=8:
        ww=np.random.default_rng(seed).multinomial(len(b),np.ones(len(b))/len(b),size=399)
        rr=(ww@num)/(ww@den);lo,hi=np.quantile(rr,[.025,.975])
    return dict(estimate=pt,lo=lo,hi=hi,records=len(v),blocks=len(b),strata=len(np.unique(g)))

def score(sp,sn,si,lab,z0,z1,site0,site1,eco0,eco1,dist,out,seed):
    # z0/z1 here are the original native-standardized five annual climate axes.
    x,t=z0,z1;y,z=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
    cut=np.quantile(y,[.2,.8],axis=0)
    yy=C.profiles(y,cut);obs=C.profiles(z,cut)
    base=C.cellweights(sn);cells=C.cellids(sn)
    xyz=R.unit(sn.latitude,sn.longitude);tz=R.unit(si.latitude,si.longitude)
    n=len(si);nm=len(MODELS)
    strict=np.zeros(n,bool);stage=np.zeros(n,np.int8)
    loss=np.full((n,nm),np.nan);pred=np.full((n,nm,len(EVENTS)),np.nan)
    support=np.full((n,9),np.nan);ess=np.full((n,nm),np.nan)
    a,b,c,d,rich,pd0=dist
    order,by=C.grouped_target_indices(np.unique(t,axis=0,return_inverse=True)[1])
    for k,iv,ix,p in C.neighbours(x,t,base,cells):
        start,count=by[k];jj=order[start:start+count];strict[jj]=True
        known=site0[ix]>=0;mass=p[known].sum()
        support[jj,0]=mass
        ii=ix[known];pw=p[known]
        j=jj[site1[jj]>=0];stage[j]=1
        if mass<.8 or len(ii)<20 or len(np.unique(cells[ii]))<3 or not len(j):continue
        pw/=pw.sum();stage[j]=2
        # Chunk targets; same native reference set per target climate.
        step=max(8,min(128,600000//len(ii)))
        for h in range(0,len(j),step):
            j0=j[h:h+step];don=site0[ii];tar=site1[j0]
            ta=a[tar[:,None],don[None,:]];ts=b[tar[:,None],don[None,:]]
            ph=c[tar[:,None],don[None,:]];ps=d[tar[:,None],don[None,:]]
            gd=R.km(cdist(tz[j0],xyz[ii]))
            same=(eco1[j0,1,None]==eco0[ii,1])&(eco1[j0,1,None]!=ECO.MISSING)
            cross=(eco1[j0,2,None]!=eco0[ii,2])&(eco1[j0,2,None]!=ECO.MISSING)&(eco0[ii,2]!=ECO.MISSING)
            rms=np.sqrt(np.mean((t[j0,None,:]-x[ii][None,:,:])**2,axis=2))
            support[j0,1:]=np.column_stack([v@pw for v in (ta,ts,ph,ps,gd,same,cross,rms)])
            geo=pw[None,:]/(1+gd/1000.)
            w=np.stack((np.broadcast_to(pw,geo.shape),geo,geo*(1+same),geo*(1-ta),geo*(1-ph)),axis=1)
            good=[]
            for k0 in range(len(j0)):
                ok=True
                for m0 in range(nm):
                    u=w[k0,m0]>1e-15
                    ok &= u.sum()>=20 and len(np.unique(cells[ii][u]))>=3
                good.append(ok)
            ok=np.asarray(good,bool)
            if not ok.any():continue
            j0=j0[ok];w=w[ok];w/=w.sum(2,keepdims=True)
            stage[j0]=3
            ess[j0]=1/np.sum(w*w,axis=2)
            pred[j0]=w@yy[ii]
            sq=cdist(z[j0],y[ii],"sqeuclidean")
            with np.errstate(divide="ignore"):
                loss[j0]=-logsumexp(-.5*sq[:,None,:]/F.H**2+np.log(w),axis=2)+3*np.log(F.H*np.sqrt(2*np.pi))
    old=int((strict&(lab==1)).sum())
    assert old=={"Cirsium arvense":2746,"Cirsium vulgare":631}[sp],("STRICT_DONOR_DRIFT",sp,old)
    valid=stage==3;assert np.isfinite(loss[valid]).all()
    if valid.any():
        np.testing.assert_allclose(pred[valid,:,3:12].reshape(-1,nm,3,3).sum(3),1,atol=1e-9)
    td=si.tdwg1.astype(str).to_numpy();block=R.block(si);g=np.array([f"{r}:{b}" for r,b in zip(td,block)])
    users=si.user_id.astype(str).to_numpy();south=si.latitude.to_numpy()<0
    scopes=[("all",np.ones(n,bool)),("north",~south),("south",south)]
    scopes += [("TDWG_"+r,td==r) for r in sorted(set(td))]
    for name,scope in scopes:
        for cls in ("all","core","exterior"):
            m=scope if cls=="all" else scope&(lab==(0 if cls=="core" else 1))
            q=m&valid
            meta=dict(species=sp,scope=name,climate_class=cls)
            out["support"].append(dict(**meta,records=int(m.sum()),target_grid_known=int((m&(site1>=0)).sum()),
                strict_donors=int((m&strict).sum()),bee_donor_mass_supported=int((m&(stage>=2)).sum()),
                shared_score_records=int(q.sum()),blocks=len(np.unique(block[q])),
                target_bee_hexes=len(np.unique(site1[q])),observers=len(np.unique(users[q]))))
            if q.sum()<20:continue
            v=obs[q];pr=pred[q];l=loss[q]
            vals={"logscore":l,"marginal_brier":((pr[:,:,3:12]-v[:,None,3:12])**2).mean(2),
                  "paired_brier":((pr[:,:,12:]-v[:,None,12:])**2).mean(2),
                  "low_chroma_brier":(pr[:,:,LOW]-v[:,None,LOW])**2}
            features=("retained_donor_mass","taxonomic_simpson","taxonomic_sorensen","phylogenetic_simpson",
                "phylogenetic_sorensen","geographic_km","same_biome_mass","cross_realm_mass","climate_RMS")
            for mode,ob in (("observer",True),("record",False)):
                def est(v):return estimate(v,block[q],g[q],users[q],ob,seed)
                for k0,key in enumerate(features):
                    out["features"].append(dict(**meta,weight=mode,metric=key,**est(support[q,k0])))
                for k0,model in enumerate(MODELS):
                    for metric,a0 in vals.items():
                        out["scores"].append(dict(**meta,weight=mode,model=model,metric=metric,**est(a0[:,k0])))
                        if k0:
                            control=0 if k0==1 else 1
                            out["gains"].append(dict(**meta,weight=mode,model=model,control=MODELS[control],metric=metric,
                                **est(a0[:,control]-a0[:,k0])))
                    out["features"].append(dict(**meta,weight=mode,metric="donor_ESS_"+model,**est(ess[q,k0])))
                    for h0 in (0,1,2,LOW):
                        out["profiles"].append(dict(**meta,weight=mode,model=model,endpoint=EVENTS[h0],kind="predicted",
                            **est(pr[:,k0,h0])))
                for h0 in (0,1,2,LOW):
                    out["profiles"].append(dict(**meta,weight=mode,model="observed",endpoint=EVENTS[h0],kind="observed",**est(v[:,h0])))
    print(sp,"strict exterior",old,"shared score records",int(valid.sum()),flush=True)

def cohort(sp,f,env,ref_ids):
    cf=f.dropna(subset=list(A.AXES));sn0,si0=[cf.loc[cf.range_state==k] for k in A.RANGES]
    en=env[env._range=="native"];ei=env[env._range=="introduced"]
    rn,ri=[cf.loc[(cf.range_state==k)&cf.obs_id.isin(ref_ids)] for k in A.RANGES]
    tr,edges,on,oi=N._pca_env_2d(en,ei,rn,ri,return_grid=True)
    np.testing.assert_allclose(1-abs(on-oi).sum()/2,F.OLD_D[sp],atol=1e-5)
    nat,inv=F.raw_pca(tr,edges,en,ei,sn0,si0)["records"]
    sn,si=[R.eligible(f.loc[f.range_state==k]) for k in A.RANGES]
    assert (len(sn),len(si))==F.COUNTS[sp]
    lab=F.labels(si,tr,edges,nat,inv,"core95")
    assert tuple(int((lab==k).sum()) for k in (0,1,-1))==P.P.EXPECTED[sp]
    x,t=F.zscale(sn[list(A.AXES)].to_numpy(float),si[list(A.AXES)].to_numpy(float))
    return sn,si,lab,x,t

def self_test():
    m=np.array([[1,1,0],[0,1,1],[0,1,0]],bool)
    a,b,_=dissimilarity(m)
    np.testing.assert_allclose(a,[[0,.5,0],[.5,0,0],[0,0,0]])
    np.testing.assert_allclose(b[0,2],1/3)
    a,b,_=dissimilarity(m,[2,1,3])
    np.testing.assert_allclose(a[0,1],2/3)
    print("PASS Simpson turnover, nestedness, and weighted-branch identities",flush=True)

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    grid,pr,tree,shared=source()
    auth=A.authority_source((A.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=A.ROOT/"private/rasters")
    measured=A.load_three_axis(A.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    items=[];all_sites=set();coverage=[]
    for sp,f in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,lab,x,t=cohort(sp,f.sort_values("obs_id",kind="stable"),env,ref_ids)
        a,b=assign(grid,sn),assign(grid,si);all_sites.update(a);all_sites.update(b)
        e,rc=ECO.assign(pd.concat([sn,si],ignore_index=True),C.ECO_ROOT)
        assert rc["status"]=="SOURCE_GATE_PASSED"
        items.append((sp,sn,si,lab,x,t,a,b,e[:len(sn)],e[len(sn):]))
        for label,f0,h in (("native",sn,a),("introduced",si,b)):
            coverage.append(dict(species=sp,range=label,records=len(f0),bee_grid_known=int((h!="").sum()),
                unique_bee_hexes=len(set(h)-{""}),blocks=len(np.unique(R.block(f0.loc[h!=""])))))
    pd.DataFrame(coverage).to_csv(OUT/"grid_coverage.csv",index=False)
    print(pd.DataFrame(coverage).to_string(index=False),flush=True)
    assert sum(len(k[1])+len(k[2]) for k in items)==161089
    dist,row=distances(pr,tree,shared,sorted(all_sites-{""}))
    out={k:[] for k in ("support","features","scores","gains","profiles")}
    for i,(sp,sn,si,lab,x,t,a,b,e0,e1) in enumerate(items):
        site0=np.array([row.get(k,-1) for k in a]);site1=np.array([row.get(k,-1) for k in b])
        score(sp,sn,si,lab,x,t,site0,site1,e0,e1,dist,out,SEED+i*1000)
        for k,rows in out.items():
            d=pd.DataFrame(rows);assert not set(d)&{"obs_id","user_id","latitude","longitude","siteid"}
            d.to_csv(OUT/(k+".csv"),index=False)
    receipt("receipt",dict(status="COMPLETE",aggregate_only=True,model_names=MODELS,raw_eligible=161089,
        strict_original_core_exterior_replayed=True,bandwidth=F.H,bootstrap=399,
        no_target_fitting=True,no_causal_claim=True,limits="conditional fixed source; potential bee fauna not realized pollinators; no new p-values"))
    print(pd.DataFrame(out["support"]).query("scope in ['all','north','south']").to_string(index=False),flush=True)
    d=pd.DataFrame(out["gains"])
    if len(d):print(d.query("scope == 'all' and weight == 'observer' and metric == 'logscore'").to_string(index=False),flush=True)
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    elif "--source-only" in sys.argv:
        OUT.mkdir(parents=True,exist_ok=True)
        source()
    else:main()
