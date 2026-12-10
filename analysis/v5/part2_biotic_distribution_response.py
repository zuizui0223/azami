"""Absolute biotic discontinuity and signed distribution responses.
One fixed kernel-feature regression on previous annual/flowering support.
No rarity response, target-dependent donor selection, tuning, or row exports.
"""
import sys,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from analysis.v5 import part2_bee_discontinuity_transfer as T
from analysis.v5 import part2_redistribution_mechanism_audit as B
C,R,F,A,N,ECO=T.C,T.R,T.F,T.A,T.N,T.ECO
OUT=A.ROOT/"part2_biotic_distribution_response"
SEED=20261210
M=256
H=.5
LAM=.1
OMEGA=np.random.default_rng(SEED).normal(0,1/(np.sqrt(2)*H),(M,3))
DOMAINS=("annual","flowering")
MODELS=("native_donor","climate_geo_context","plus_taxonomic","plus_phylogenetic")
# Two known-context fractions are explicit, rather than assuming
# unassigned ecoregions are biologically different.
FEATURES=("annual_1","annual_2","annual_3","annual_4","annual_5",
          "flower_1","flower_2","flower_3","nearest_geo_log",
          "donor_geo_log","same_biome_mass","cross_realm_mass",
          "known_biome_mass","known_realm_mass","bee_donor_mass","south",
          "taxonomic_turnover","phylogenetic_turnover")

def phi(x):
    q=np.asarray(x,float)@OMEGA.T
    z=np.column_stack((np.cos(q),np.sin(q)))/np.sqrt(M)
    np.testing.assert_allclose(np.sum(z*z,axis=1),1,atol=1e-12)
    return z

def weights(hexes,users,observer=True):
    hexes=np.asarray(hexes);users=np.asarray(users)
    w=np.zeros(len(hexes))
    for s in np.unique(hexes):
        j=np.flatnonzero(hexes==s)
        w[j]=C.E.weights(users[j]) if observer else 1/len(j)
    w/=w.sum()
    return w

def ridge(x,y,xt,w):
    """Fixed ridge on train-only scales; intercept unpenalized."""
    mu=w@x;sd=np.sqrt(w@((x-mu)**2));ok=sd>1e-10
    a=np.column_stack((np.ones(len(x)),(x[:,ok]-mu[ok])/sd[ok]))
    b=np.column_stack((np.ones(len(xt)),(xt[:,ok]-mu[ok])/sd[ok]))
    pen=np.eye(a.shape[1])*LAM;pen[0,0]=0.
    coef=np.linalg.solve(a.T@(w[:,None]*a)+pen,a.T@(w[:,None]*y))
    return b@coef

def scores(y,hat):
    # Prediction is an embedding, not a normalized density.
    e=y-hat
    h1=np.r_[0:M//2,M:M+M//2]
    h2=np.r_[M//2:M,M+M//2:2*M]
    return np.column_stack((np.sum(e[:,:2*M]**2,axis=1),
        2*np.sum(e[:,h1]**2,axis=1),2*np.sum(e[:,h2]**2,axis=1),
        np.mean(e[:,2*M:]**2,axis=1)))

def interval(v,block,hexes,users,observer,seed):
    w=weights(hexes,users,observer);v=np.asarray(v,float)
    ids,j=np.unique(block,return_inverse=True)
    pt=float(w@v);lo=hi=np.nan
    if len(v)>=20 and len(ids)>=8 and len(np.unique(hexes))>=8:
        b=np.bincount(j,weights=w);a=np.bincount(j,weights=w*v)
        draw=np.random.default_rng(seed).multinomial(len(ids),np.ones(len(ids))/len(ids),size=399)
        lo,hi=np.quantile((draw@a)/(draw@b),[.025,.975])
    return dict(estimate=pt,lo=lo,hi=hi,records=len(v),blocks=len(ids),
                bee_hexes=len(np.unique(hexes)))

def native_donors(sp,domain,sn,si,lab,x,t,s,u,site0,site1,e0,e1,dist,response):
    # Outcome-independent matching and support; response contains only
    # native outcomes. Equal native occupied cell weights are unchanged.
    a,b=(x,t) if domain=="annual" else (s,u)
    cells=C.cellids(sn);base=C.cellweights(sn)
    xyz=R.unit(sn.latitude,sn.longitude);tz=R.unit(si.latitude,si.longitude)
    near=R.km(cKDTree(xyz).query(tz,k=1)[0])
    n=len(si);strict=np.zeros(n,bool);stage=np.zeros(n,np.int8)
    pred=np.full((n,response.shape[1]),np.nan)
    v=np.full((n,len(FEATURES)),np.nan)
    v[:,:8]=np.column_stack((t,u));v[:,8]=np.log1p(near)
    v[:,15]=si.latitude.to_numpy()<0
    tax,_,phy,_,_,_=dist
    order,by=C.grouped_target_indices(np.unique(b,axis=0,return_inverse=True)[1])
    for k,_,ix,p in C.neighbours(a,b,base,cells):
        start,count=by[k];jj=order[start:start+count];strict[jj]=True
        use=site0[ix]>=0;mass=p[use].sum()
        j=jj[site1[jj]>=0];stage[j]=1
        ii=ix[use];pw=p[use]
        if mass<.8 or len(ii)<20 or len(np.unique(cells[ii]))<3 or not len(j):continue
        pw/=pw.sum()
        # All known-grid donors, even zero bee similarity to target.
        pred[j]=pw@response[ii];stage[j]=2;v[j,14]=mass
        he=np.bincount(site0[ii],weights=pw,minlength=len(tax))
        nz=np.flatnonzero(he)
        v[j,16]=tax[np.ix_(site1[j],nz)]@he[nz]
        v[j,17]=phy[np.ix_(site1[j],nz)]@he[nz]
        step=max(8,min(128,600000//len(ii)))
        for k0 in range(0,len(j),step):
            j0=j[k0:k0+step]
            gd=R.km(cdist(tz[j0],xyz[ii]))
            kb=(e1[j0,1,None]!=ECO.MISSING)&(e0[ii,1]!=ECO.MISSING)
            kr=(e1[j0,2,None]!=ECO.MISSING)&(e0[ii,2]!=ECO.MISSING)
            same=kb&(e1[j0,1,None]==e0[ii,1])
            cross=kr&(e1[j0,2,None]!=e0[ii,2])
            v[j0,9]=np.log1p(gd@pw)
            v[j0,10:14]=np.column_stack([q@pw for q in (same,cross,kb,kr)])
    old=int((strict&(lab==1)).sum())
    expected={("Cirsium arvense","annual"):2746,("Cirsium vulgare","annual"):631,
              ("Cirsium arvense","flowering"):9946,("Cirsium vulgare","flowering"):12867}
    assert old==expected[(sp,domain)],("STRICT_SUPPORT_DRIFT",sp,domain,old)
    if domain=="flowering":
        old_south=int((strict&(lab==1)&(si.latitude.to_numpy()<0)).sum())
        assert old_south=={"Cirsium arvense":321,"Cirsium vulgare":2041}[sp]
    valid=stage==2
    assert np.isfinite(v[valid]).all() and np.isfinite(pred[valid]).all()
    assert np.all((v[valid,16:]>=-1e-10)&(v[valid,16:]<=1+1e-10))
    return dict(strict=strict,valid=valid,stage=stage,features=v,pred=pred)

def crossfit(sp,domain,si,hexes,response,d,out):
    v=d["features"];pred=d["pred"];eligible=d["valid"]
    block=R.block(si);reg=si.tdwg1.astype(str).to_numpy()
    user=si.user_id.astype(str).to_numpy()
    # Only retain per-target scores and three signed means; avoid retaining
    # four full 512-coordinate predictions for every record.
    loss=np.full((len(si),len(MODELS),4),np.nan)
    fit_means=np.full((len(si),len(MODELS),3),np.nan)
    passed=np.zeros(len(si),bool)
    for region in sorted(set(reg)):
        test=eligible&(reg==region)
        if not test.any():continue
        tr=eligible&(reg!=region)&~np.isin(hexes,hexes[test])&~np.isin(block,block[test])&~np.isin(user,user[test])
        it=np.flatnonzero(tr);ie=np.flatnonzero(test)
        meta=dict(species=sp,domain=domain,destination=region,test_records=len(ie),
                  train_records=len(it),train_blocks=len(np.unique(block[tr])),
                  train_hexes=len(np.unique(hexes[tr])),train_destinations=len(np.unique(reg[tr])))
        ok=len(it)>=20 and meta["train_blocks"]>=8 and meta["train_hexes"]>=8 and meta["train_destinations"]>=2
        if ok:
            w=weights(hexes[tr],user[tr])
            q=v[tr,16:]
            sd=np.sqrt(w@((q-w@q)**2))
            ok=bool(np.all(sd>1e-8))
        if not ok:
            out["folds"].append(dict(**meta,status="insufficient_training_support"));continue
        assert not (set(hexes[tr])&set(hexes[test]) or set(block[tr])&set(block[test]) or set(user[tr])&set(user[test]))
        res=response[tr]-pred[tr]
        actual=response[ie]
        hat=pred[ie]
        loss[ie,0]=scores(actual,hat);fit_means[ie,0]=hat[:,2*M:]
        for j,cols in enumerate((np.arange(16),np.r_[0:16,16],np.r_[0:16,17]),start=1):
            hat=pred[ie]+ridge(v[tr][:,cols],res,v[test][:,cols],w)
            loss[ie,j]=scores(actual,hat);fit_means[ie,j]=hat[:,2*M:]
        passed[ie]=True
        out["folds"].append(dict(**meta,status="evaluated"))
    assert np.isfinite(loss[passed]).all()
    np.testing.assert_allclose(loss[passed,:,0],loss[passed,:,1:3].mean(2),atol=1e-12)
    d.update(passed=passed,loss=loss,fit_means=fit_means)

def summaries(sp,domain,si,lab,hexes,response,d,out,seed,common=None):
    block=R.block(si);user=si.user_id.astype(str).to_numpy()
    south=si.latitude.to_numpy()<0;reg=si.tdwg1.astype(str).to_numpy()
    scopes=[("all",np.ones(len(si),bool)),("north",~south),("south",south)]
    scopes += [("TDWG_"+r,reg==r) for r in sorted(set(reg))]
    names=("joint_kernel_loss","kernel_half_1_loss","kernel_half_2_loss","mean_trait_mse")
    for scope,m in scopes:
        for cls in ("all","core","exterior"):
            mask=m.copy() if cls=="all" else m&(lab==(0 if cls=="core" else 1))
            if common is not None:mask &=common
            valid=mask&d["valid"];q=mask&d["passed"]
            meta=dict(species=sp,domain=domain,support="own" if common is None else "shared_heldout",
                      scope=scope,climate_class=cls)
            out["support"].append(dict(**meta,records=int(mask.sum()),
                strict_donors=int((mask&d["strict"]).sum()),
                eligible=int(valid.sum()),eligible_blocks=len(np.unique(block[valid])),
                eligible_hexes=len(np.unique(hexes[valid])),evaluated=int(q.sum()),
                eval_blocks=len(np.unique(block[q])),eval_hexes=len(np.unique(hexes[q]))))
            for mode,ob in (("hex_observer",True),("hex_record",False)):
                if valid.sum()>=20:
                    for j,key in enumerate(FEATURES[9:],start=9):
                        out["context"].append(dict(**meta,weight=mode,feature=key,
                           **interval(d["features"][valid,j],block[valid],hexes[valid],user[valid],ob,seed)))
                if q.sum()<20:continue
                def est(x):return interval(x,block[q],hexes[q],user[q],ob,seed)
                for j,model in enumerate(MODELS):
                    for k,key in enumerate(names):
                        vals=d["loss"][q,j,k]
                        out["scores"].append(dict(**meta,weight=mode,model=model,metric=key,**est(vals)))
                        if j:
                            control=0 if j==1 else 1
                            out["gains"].append(dict(**meta,weight=mode,model=model,control=MODELS[control],
                                metric=key,**est(d["loss"][q,control,k]-vals)))
                    for h,trait in enumerate(C.ENDPOINTS[:3]):
                        out["mean_profiles"].append(dict(**meta,weight=mode,model=model,endpoint=trait,kind="predicted_minus_donor",
                            **est(d["fit_means"][q,j,h]-d["pred"][q,2*M+h])))
                for h,trait in enumerate(C.ENDPOINTS[:3]):
                    out["mean_profiles"].append(dict(**meta,weight=mode,model="observed",endpoint=trait,kind="observed_minus_donor",
                        **est(response[q,2*M+h]-d["pred"][q,2*M+h])))

def self_test():
    rng=np.random.default_rng(13);z=rng.normal(size=(80,3));p=phi(z)
    exact=np.exp(-cdist(z,z,"sqeuclidean")/(4*H*H))
    err=float(np.sqrt(np.mean((p@p.T-exact)**2)))
    print("Fixed-feature synthetic RMSE",err,flush=True)
    np.testing.assert_allclose(p@p.T,(p@p.T).T)
    x=rng.normal(size=(40,3));w=np.ones(40)/40;y=np.ones((40,5))*3
    np.testing.assert_allclose(ridge(x,y,x,w),y,atol=1e-12)
    a=np.column_stack((p,z));b=scores(a,a)
    np.testing.assert_allclose(b,0)
    b=scores(a,a+.01)
    np.testing.assert_allclose(b[:,0],b[:,1:3].mean(1))
    w=weights(np.array([1,1,1,2]),np.array(["a","a","b","a"]))
    np.testing.assert_allclose(w,[.125,.125,.25,.5])
    print("PASS fixed kernel features, ridge and independent hex weighting",flush=True)

def main():
    OUT.mkdir(parents=True,exist_ok=True);T.OUT=OUT
    grid,pr,tree,shared=T.source()
    assert len(shared)==3369 and len(grid)==2647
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
    items=[];sites=set()
    for sp,f in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,lab,x,t=T.cohort(sp,f.sort_values("obs_id",kind="stable"),env,ref_ids)
        frame=pd.concat((sn,si),ignore_index=True);n=len(sn)
        ab,dates=B.exposure(frame);assert np.isfinite(ab).all()
        mu,sd=B.scale_exposure(ab[:n],C.cellweights(sn));ab=(ab-mu)/sd
        a,b=T.assign(grid,sn),T.assign(grid,si);sites.update(a);sites.update(b)
        eco,rc=ECO.assign(frame,C.ECO_ROOT);assert rc["status"]=="SOURCE_GATE_PASSED"
        items.append((sp,sn,si,lab,x,t,ab[:n],ab[n:],a,b,eco[:n],eco[n:]))
    assert sum(len(k[1])+len(k[2]) for k in items)==161089
    dist,row=T.distances(pr,tree,shared,sorted(sites-{""}))
    out={k:[] for k in ("folds","support","context","scores","gains","mean_profiles")}
    for i,(sp,sn,si,lab,x,t,s,u,a,b,e0,e1) in enumerate(items):
        h0=np.array([row.get(k,-1) for k in a]);h1=np.array([row.get(k,-1) for k in b])
        y,z=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
        yn=np.column_stack((phi(y),y));yi=np.column_stack((phi(z),z))
        by={}
        for domain in DOMAINS:
            d=native_donors(sp,domain,sn,si,lab,x,t,s,u,h0,h1,e0,e1,dist,yn)
            print(sp,domain,"eligible",int(d["valid"].sum()),flush=True)
            crossfit(sp,domain,si,h1,yi,d,out)
            print(sp,domain,"heldout",int(d["passed"].sum()),flush=True)
            summaries(sp,domain,si,lab,h1,yi,d,out,SEED+1000*i)
            by[domain]=d
        common=by["annual"]["passed"]&by["flowering"]["passed"]
        for domain in DOMAINS:summaries(sp,domain,si,lab,h1,yi,by[domain],out,SEED+1000*i,common)
        for k,rows in out.items():
            q=pd.DataFrame(rows)
            assert not set(q)&{"obs_id","user_id","latitude","longitude","siteid","hex"}
            q.to_csv(OUT/(k+".csv"),index=False)
    T.receipt("receipt",dict(status="COMPLETE",source="same S2 and pinned bee grid/consensus",
        response="fixed RFF embedding residual + signed three traits, not rarity or exact density",
        seed=SEED,frequencies=M,bandwidth=H,ridge_penalty=LAM,features=list(FEATURES),
        models=list(MODELS),heldout="TDWG destination, remove shared hex/block/observer",
        weights="equal hex and observer, equal record within hex sensitivity",
        bootstrap=399,annual_and_flowering_support_replayed=True,
        no_target_donor_fit=True,aggregate_only=True,no_new_p_values=True,no_causal_claim=True))
    q=pd.DataFrame(out["support"])
    print(q.query("support == 'own' and scope in ['all','south']").to_string(index=False),flush=True)
    q=pd.DataFrame(out["gains"])
    if len(q):print(q.query("support == 'own' and scope in ['all','south'] and metric == 'joint_kernel_loss' and weight == 'hex_observer'").to_string(index=False),flush=True)

if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    elif "--source-only" in sys.argv:
        OUT.mkdir(parents=True,exist_ok=True);T.OUT=OUT;T.source()
    else:main()
