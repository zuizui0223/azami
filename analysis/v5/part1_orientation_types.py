"""Exploratory photo-orientation composition, same frozen native cohort.

Primary 45/135 degree categories, sensitivity 30/150 and 60/120.
A taxon-cell's response is the mean of its observation one-hot vectors, not
a category applied to its median angle. No photo interpreted as independent
biological individuals. No evolutionary transition or true gravity claim.
"""
import argparse,json,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import logsumexp
from analysis.v4.s1_climate_trait_hypervolume import load_source,geo_aggregate,standardise_cells,PHENOTYPE
from analysis.v4 import s1_h3_climate_analogue_alignment as h
from analysis.v5.part1_section_workflow import design,EXTRA,THRESH,MAP,AXES
from analysis.v5.part1_section_integration import resolve,cov
from analysis.v5.part1_section_reanalysis import node_weights
from analysis.v5.part1_all_community_sensitivity import aggregate,solve,interval

BOOT=19999
THRESHOLDS=((45,135),(30,150),(60,120))
CLASSES=("up","horizontal","down")
KEY=["accepted_key","_latcell","_loncell"]
SCOPES=("all_reference","mapped","supported","section_weighted")
FOCUS=0
XCOL=["_z0","_z1","_z2","_z6","_z7"]
YCOL=["_z3","_z4","_z5"]
DRAWS=24
CROSS=np.indices((8,8)).reshape(2,-1)

def classify(a,low,high):
    a=np.asarray(a,float)
    assert np.isfinite(a).all() and ((a>=0)&(a<=180)).all()
    # Inclusive lower edge for each successive class.
    return np.column_stack([a<low,(a>=low)&(a<high),a>=high]).astype(float)

def cols():
    return [f"t{a}_{b}_{c}" for a,b in THRESHOLDS for c in CLASSES]

def cells_with_shares(d,deg):
    cells,_=geo_aggregate(d,deg,EXTRA);z,_=standardise_cells(cells,EXTRA)
    q=d[KEY[:1]+["latitude","longitude",PHENOTYPE[0]]].copy()
    q["_latcell"]=np.floor((q.latitude+90)/deg).astype(int)
    q["_loncell"]=np.floor((q.longitude+180)/deg).astype(int)
    q[cols()]=np.column_stack([classify(q[PHENOTYPE[0]],a,b) for a,b in THRESHOLDS])
    v=q.groupby(KEY,sort=True)[cols()].mean().reset_index()
    z=z.merge(v,on=KEY,validate="one_to_one")
    assert len(z)==len(cells)
    for j in range(3):
        np.testing.assert_allclose(z[cols()[3*j:3*j+3]].sum(1),1,atol=1e-12)
    return z

def multinomial(x,y,ids,fac):
    """Fractional multinomial likelihood; taxon-specific penalized intercepts.

    Equal cell weight within taxon, prespecified 1e-4 intercept ridge and
    1e-6 shared slope ridge (objective normalized by total weight).
    Point-only nonlinear sensitivity; not a fitted random-effects variance.
    """
    n=len(fac);p=x.shape[1]
    keep=fac[ids]>0;ids=ids[keep];x=x[keep];y=y[keep]
    ncell=np.bincount(ids,minlength=n);w=fac[ids]/ncell[ids]
    w/=w.sum()
    tw=np.bincount(ids,weights=w,minlength=n)
    def fun(z):
        a=z[:n*2].reshape(n,2);b=z[n*2:].reshape(p,2)
        v=np.column_stack([np.zeros(len(x)),a[ids]+x@b])
        lse=logsumexp(v,axis=1)
        pred=np.exp(v-lse[:,None]);r=(pred[:,1:]-y[:,1:])*w[:,None]
        ga=np.column_stack([np.bincount(ids,weights=r[:,i],minlength=n) for i in range(2)])
        loss=w@(lse-(y*v).sum(1))+.5e-4*np.sum(tw[:,None]*a*a)+.5e-6*np.sum(b*b)
        return loss,np.r_[(ga+1e-4*tw[:,None]*a).ravel(),(x.T@r+1e-6*b).ravel()]
    fit=minimize(fun,np.zeros(2*(n+p)),jac=True,method="L-BFGS-B",options={"maxiter":1200,"gtol":1e-9,"ftol":1e-12})
    if not fit.success:return None
    a=fit.x[:2*n].reshape(n,2);b=fit.x[2*n:].reshape(p,2)
    L=np.column_stack([np.zeros(len(x)),a[ids]+x@b])
    P=np.exp(L-logsumexp(L,axis=1)[:,None]);B=np.column_stack([np.zeros(p),b])
    # Average local derivative of each class probability, not a 1-SD contrast.
    der=P[:,None,:]*(B[None,:,:]-np.einsum("nt,pt->np",P,B)[:,:,None])
    ame=np.einsum("n,npt->pt",w,der)
    assert np.max(np.abs(ame.sum(1)))<1e-9
    return ame

def taxon_matrices(taxa,regional=False,minphotos=False):
    matrices=[];eligible=[];ncell=[];npht=[]
    for t in taxa:
        keep=t["n"]>=5 if minphotos else np.ones(len(t["x"]),bool)
        X=t["x"][keep];Y=t["y"][keep];regions=t["region"][keep]
        if regional:
            # Within-taxon within fixed 20-degree geographic blocks; only
            # multi-cell blocks identify slopes. Same taxon weighting.
            ok=np.zeros(len(X),bool)
            for r in np.unique(regions):
                k=regions==r
                if k.sum()>=2:ok|=k
            X=X[ok];Y=Y[ok];regions=regions[ok]
        ncell.append(len(X));npht.append(int(t["n"][keep].sum()) if not regional else int(t["n"][keep][ok].sum()))
        eligible.append(len(X)>=8)
        if len(X)<8:matrices.append(np.zeros((15,15)));continue
        Z=np.column_stack([X,Y]);C=Z.copy()
        if regional:
            for r in np.unique(regions):
                k=regions==r;C[k]-=C[k].mean(0)
        else:C-=C.mean(0)
        matrices.append(C.T@C/len(C))
    return np.stack(matrices),np.array(eligible),np.array(ncell),np.array(npht)

def bootstrap_nodes(lab,deg):
    n=len(lab)
    W0=np.vstack([np.ones(n,int),np.random.default_rng(20261112).multinomial(n,np.full(n,1/n),size=BOOT)])
    W1=node_weights(lab,BOOT,202612081+deg)
    return W0,W1

def outrows(v,deg,level,scope,nt,ng,draws):
    rows=[]
    for j,ax in enumerate(AXES):
        for k,(l,r) in enumerate(THRESHOLDS):
            for t,c in enumerate(CLASSES):
                rr=interval(v[:,j,3*k+t]*100,BOOT)
                rows.append(dict(degrees=deg,level=level,scope=scope,threshold=f"{l}/{r}",axis=ax,response=c,
                     units="percentage_points_per_pooled_cell_SD",taxa=nt,groups=ng,draws=draws,**rr))
        rr=interval(v[:,j,9],BOOT)
        rows.append(dict(degrees=deg,level=level,scope=scope,threshold="continuous",axis=ax,response="angle_median_z",
            units="pooled_trait_SD_per_pooled_cell_SD",taxa=nt,groups=ng,draws=draws,**rr))
    return rows

def pair_stage(taxa,lab,deg,scopes,W0,W1):
    n=len(taxa);sector=np.array([t["sector"] for t in taxa]);rng=np.random.default_rng(20261109)
    sm={s:np.zeros((BOOT+1,15,15)) for s in scopes};valid={s:np.ones(BOOT+1,bool) for s in scopes};sup={s:[] for s in scopes}
    u,v=CROSS
    for _ in range(DRAWS):
        ids=[rng.choice(len(t["x"]),8,replace=False) for t in taxa]
        X,Y,old_y=(np.stack([t[k][i] for t,i in zip(taxa,ids)]) for k in ("x","y","original_traits"))
        p,m=h.matched_pairs(X,old_y,sector,THRESH);assert m["status"]=="qualified"
        a,b=p["i"],p["j"]
        D=np.concatenate([X[a[:,None],u]-X[b[:,None],v],Y[a[:,None],u]-Y[b[:,None],v]],axis=2)
        D-=D.mean(1,keepdims=True)
        G=np.einsum("nki,nkj->nij",D,D)/64
        for s,f in scopes.items():
            keep=(f[a]*f[b])>0;nt=len(set(a[keep])|set(b[keep]));ng=int(keep.sum())
            if nt<8 or ng<10:continue
            sup[s].append((nt,ng))
            W=W0 if s=="all_reference" else W1
            for start in range(0,BOOT+1,512):
                end=min(BOOT+1,start+512)
                w=W[start:end,a]*W[start:end,b]*(f[a]*f[b])[None,:]
                valid[s][start:end]&=w.sum(1)>0
                sm[s][start:end]+=aggregate(G,w)
    rows=[]
    reference=pd.read_csv("analysis/v5/results/part1_final_frozen/primary_tests_log_precision.csv")
    for s in scopes:
        nd=len(sup[s]);v=np.full((BOOT+1,5,10),np.nan)
        if nd>=12:
            v=solve(sm[s]/nd,5,10);v[~valid[s]]=np.nan
            for j in range(3):np.testing.assert_allclose(v[0,:,j*3:j*3+3].sum(1),0,atol=1e-10)
        if s=="all_reference":
            ref=reference[(reference.degrees==deg)&(reference.scope==s)&(reference.module=="signed")&(reference.level=="all_cells:within_pair")&(reference.endpoint=="angle")].set_index("term")
            for j,ax in enumerate(AXES):
                np.testing.assert_allclose(v[0,j,9],ref.loc[ax,"estimate"],atol=1e-8)
        rows+=outrows(v,deg,"original_cross_sector_pair",s,min((x[0] for x in sup[s]),default=0),min((x[1] for x in sup[s]),default=0),nd)
    return rows

def run(deg,d,raw,mp):
    z=cells_with_shares(d,deg);assert (z.accepted_key.nunique(),len(z))=={1:(63,7117),5:(31,814)}[deg]
    taxa=[];keys=[];hist=[];descriptive=[]
    for k,g in z.groupby("accepted_key",sort=True):
        keys.append(k)
        x=g[XCOL].to_numpy(float)
        y=np.column_stack([g[cols()].to_numpy(float),g["_z3"].to_numpy(float)])
        region=(np.floor((g.latitude+90)/20)*18+np.floor((g.longitude+180)/20)).astype(int).to_numpy()
        taxa.append(dict(x=x,y=y,original_traits=g[YCOL].to_numpy(float),n=g.n_photos.to_numpy(int),region=region,
            sector=int(np.bincount(h.geographic_sector(g.longitude.to_numpy()),minlength=3).argmax())))
    lab=resolve(raw,keys,mp);scopes,_=design(lab);scopes={s:scopes[s] for s in SCOPES}
    assert int((lab!="unmapped").sum())=={1:53,5:29}[deg]
    W0,W1=bootstrap_nodes(lab,deg)
    # Every historical section with sufficient taxa; no grouping of unknowns.
    sec={s:(lab==s).astype(float) for s in np.unique(lab) if s!="unmapped" and (lab==s).sum()>=8}
    direct={**scopes,**sec}
    rows=[];models=[];supports=[]
    for level,regional,minphotos in [("within_taxon",False,False),("within_taxon_region20",True,False),("within_taxon_min5photos",False,True)]:
        mats,eligible,ncell,nphoto=taxon_matrices(taxa,regional,minphotos)
        for s,f0 in (direct if level=="within_taxon" else scopes).items():
            f=f0*eligible;keep=f>0;nt=int(keep.sum());ng=int(ncell[keep].sum())
            W=W0 if s=="all_reference" else W1
            v=np.full((BOOT+1,5,10),np.nan)
            if nt>=8:
                v=solve(aggregate(mats,W*f[None,:]),5,10)
                v[(W*f[None,:]).sum(1)==0]=np.nan
                for j in range(3):np.testing.assert_allclose(v[0,:,j*3:j*3+3].sum(1),0,atol=1e-9)
            rows+=outrows(v,deg,level,s,nt,ng,0)
            supports.append(dict(degrees=deg,level=level,scope=s,taxa=nt,taxon_cells=ng,observations=int(nphoto[keep].sum())))
            if level!="within_taxon":continue
            if nt>=8:
                mu=np.stack([t["y"].mean(0) for t in taxa]);mean=f@mu/f.sum()
                for j,(l,r) in enumerate(THRESHOLDS):
                    for t,c in enumerate(CLASSES):descriptive.append(dict(degrees=deg,scope=s,threshold=f"{l}/{r}",response=c,percent=100*mean[3*j+t]))
                # Nonlinear fractional multinomial point check, all 3 cutoffs.
                X=np.concatenate([t["x"]-t["x"].mean(0) for t in taxa]);Y=np.concatenate([t["y"] for t in taxa])
                ids=np.repeat(np.arange(len(taxa)),[len(t["x"]) for t in taxa])
                for j,(l,r) in enumerate(THRESHOLDS):
                    ame=multinomial(X,Y[:,3*j:3*j+3],ids,f)
                    for i,ax in enumerate(AXES):
                        for k,c in enumerate(CLASSES):
                            models.append(dict(degrees=deg,scope=s,threshold=f"{l}/{r}",axis=ax,response=c,
                                marginal_pp_per_SD=float(100*ame[i,k]) if ame is not None else np.nan,status="converged" if ame is not None else "failed"))
    rows+=pair_stage(taxa,lab,deg,scopes,W0,W1)
    return rows,models,supports,descriptive

def main():
    p=argparse.ArgumentParser()
    for name in ("source","receipt","out"):p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args();d,prov=load_source(a.source,a.receipt,EXTRA)
    assert len(d)==157822
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False)
    assert len(raw)==313350
    t=pd.read_csv(MAP);assert len(t)==174 and t.species.is_unique
    mp=dict(zip(t.species,t.scheme+":"+t.section))
    out={k:[] for k in ("coefficients","multinomial_point_check","support","frequencies")}
    for deg in (1,5):
        for k,v in zip(out,run(deg,d,raw,mp),strict=True):out[k]+=v
    a.out.mkdir(parents=True,exist_ok=True)
    for k,v in out.items():
        q=pd.DataFrame(v)
        assert not any(x in q for x in ("accepted_key","taxon_name","obs_id","latitude","longitude"))
        q.to_csv(a.out/(k+".csv"),index=False)
        if k=="coefficients":
            q=q[(q.axis=="annual_rain")&((q.threshold=="45/135")|(q.scope=="all_reference"))]
        elif k=="multinomial_point_check":q=q[(q.axis=="annual_rain")&(q.threshold=="45/135")]
        elif k=="frequencies":q=q[q.threshold=="45/135"]
        print(k.upper()+"_BEGIN\n"+q.to_csv(index=False,float_format="%.9g")+k.upper()+"_END",flush=True)
    (a.out/"receipt.json").write_text(json.dumps(dict(status="exploratory_orientation_composition",source=prov,
        thresholds=THRESHOLDS,bootstrap=BOOT,climate_axes=list(AXES),map_sha256=hashlib.sha256(MAP.read_bytes()).hexdigest(),
        observation_unit="one image-level representative angle per qualified observation; shares before cell aggregation",
        primary="taxon-centered 5-axis joint linear composition regression, equal cells within taxon, taxon equal",
        nonlinear="fractional multinomial logit with taxon-specific weak ridge intercepts, point marginal derivatives",
        original_result2="same exact eligible pairs, fixed 8 cells x24 draws; all-axis angle coefficients checked",
        geography_sensitivity="within taxon and 20-degree block centering; >=8 cells across multi-cell blocks",
        inference="conditional taxon bootstrap, pointwise intervals and centered-tail approximate p; no new significance selection; full axes/thresholds reported",
        unknown_not_section=True,no_new_community=True,no_PGLS=True,no_poster_changes=True,no_raw_export=True),indent=2)+"\n")
    print("PASS composition closure and original R2 continuous-angle gates",flush=True)
if __name__=="__main__":main()
