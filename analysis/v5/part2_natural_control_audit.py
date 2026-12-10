"""Frozen natural displacement control audit.
Strict historical empirical climate donor support, signed contrasts,
within-native pseudo-introduction and distance/ecoregion context.
No new significance/model/threshold search; no row-level exports.
"""
import json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from analysis.v5 import v19_ecological_bridge as E
from analysis.v5 import v19_part2_continuous_mixture as M
from analysis.v5 import v19_part2_mixture_events as V
from analysis.v5 import v19_resolve_context as ECO
P,F,R,D,A,N,W=E.P,E.F,E.R,E.D,E.A,E.N,E.W
OUT=A.ROOT/"part2_natural_control_audit"
BASE=A.ROOT/"baseline_source_transport"
ECO_ROOT=A.ROOT/"private/resolve2017"
SEED=20261209
MIN_DONORS=20
MIN_CELLS=3
MIN_TARGET=20
MIN_BLOCKS=8
H=F.H
NQ=2048
BOOT=199
SCENARIOS=("native_all","west_europe","east_europe","west_east_equal","europe_pooled","north_america_bridgehead")
PRIMARY=SCENARIOS[:4]
ENDPOINTS=tuple("mean_"+t for t in P.NAMES)+V.EVENTS
DIST_NAMES=("geographic_nearest_km","climate_nearest_rms","geographic_nearest_eligible_donor_km")
CTX_NAMES=("ecoregion","biome","realm")
GEO_EDGES=np.array([0.,100.,900.,2000.,5000.,10000.,np.inf])
CLIM_EDGES=np.array([0.,A.CALIPER,1.,2.,np.inf])

def cellids(f):
    lat=f.latitude.to_numpy(float);lon=(f.longitude.to_numpy(float)+180)%360-180
    a=np.minimum(np.floor(lat+90),179).astype(int)
    b=np.floor(lon+180).astype(int)
    return np.unique(np.column_stack([a,b]),axis=0,return_inverse=True)[1]

def cellweights(f):
    ids=cellids(f);cnt=np.bincount(ids)
    w=1/(len(cnt)*cnt[ids])
    np.testing.assert_allclose(w.sum(),1,atol=1e-10)
    return w

def destination(f,sp):
    g=R.region(f).astype("U40")
    if sp=="Cirsium vulgare":
        ix=f.latitude.between(24,46).to_numpy()&f.longitude.between(122,146).to_numpy()
        g[ix]="japan_window"
    return g

def source_specs(sp,sn,si):
    # Exact historical source windows/weights, not ancestry assignments.
    n=len(sn);f=pd.concat((sn,si),ignore_index=True)
    lat=sn.latitude.to_numpy();lon=sn.longitude.to_numpy()
    u=(lat>=35)&(lat<=65)
    west=np.flatnonzero(u&(lon>=-12)&(lon<15));east=np.flatnonzero(u&(lon>=15)&(lon<45))
    na=n+np.flatnonzero(np.isin(destination(si,sp),["north_america_prairie_proxy","north_america_other"]))
    ids=[np.arange(n),west,east,np.r_[west,east],np.r_[west,east],na]
    ans={}
    for name,ix in zip(SCENARIOS,ids):
        def good(j):return len(j)>=MIN_DONORS and len(np.unique(cellids(f.iloc[j])))>=MIN_CELLS
        ok=good(ix)
        if name=="west_east_equal":ok=ok and good(west) and good(east)
        if not ok:ans[name]=None;continue
        if name=="west_east_equal":
            w=np.r_[cellweights(f.iloc[west])/2,cellweights(f.iloc[east])/2]
        else:w=cellweights(f.iloc[ix])
        ans[name]=(ix,w)
    return f,ans

def profiles(y,cut):return np.column_stack((y,V.event_observed(y,cut)))

def neighbours(x,tar,weights,cells):
    """Unique target climate queries only. Every donor record retained.
    Exact RMS + per-axis caliper and 20-record/3-cell gate."""
    tree=cKDTree(x)
    u,iv=np.unique(tar,axis=0,return_inverse=True)
    for j in range(0,len(u),128):
        for k,nb in enumerate(tree.query_ball_point(u[j:j+128],A.CALIPER*np.sqrt(x.shape[1])+1e-10)):
            if len(nb)<MIN_DONORS:continue
            ix=np.asarray(nb,int)
            ix=ix[np.max(abs(x[ix]-u[j+k]),axis=1)<=A.MAX_AXIS+1e-10]
            if len(ix)<MIN_DONORS or len(np.unique(cells[ix]))<MIN_CELLS:continue
            w=weights[ix].copy();w/=w.sum()
            yield j+k,iv,ix,w

def grouped_target_indices(iv):
    order=np.argsort(iv,kind="stable")
    keys,starts,counts=np.unique(iv[order],return_index=True,return_counts=True)
    return order,dict(zip(keys,zip(starts,counts)))

def transport(src,tar,x,t,y,z,cut,w,ec_src,ec_tar):
    """Fit nothing on target phenotypes. Exact per-target transported
    empirical distribution weights; calculate logscore on evaluation rows."""
    n=len(t);cells=cellids(src)
    xyz=R.unit(src.latitude,src.longitude);tz=R.unit(tar.latitude,tar.longitude)
    dgeo=R.km(cKDTree(xyz).query(tz,k=1)[0])
    dc=cKDTree(x).query(t,k=1)[0]/np.sqrt(x.shape[1])
    out=dict(ok=np.zeros(n,bool),pred=np.full((n,len(ENDPOINTS)),np.nan),
             expected_climate=np.full((n,5),np.nan),donor_records=np.zeros(n,int),
             donor_cells=np.zeros(n,int),donor_eff=np.full(n,np.nan),loss=np.full(n,np.nan),
             dgeo=dgeo,dc=dc,dgeo_match=np.full(n,np.nan),
             context_known=np.zeros((n,3),bool),context_same=np.full((n,3),np.nan),
             donor_same=np.full((n,3),np.nan))
    ph=profiles(y,cut)
    for h in range(3):
        known=ec_src[:,h]!=ECO.MISSING
        out["context_known"][:,h]=(ec_tar[:,h]!=ECO.MISSING)&known.any()
        out["context_same"][out["context_known"][:,h],h]=np.isin(ec_tar[out["context_known"][:,h],h],np.unique(ec_src[known,h]))
    # One grouping per reference/target climate array (no per-query re-sort).
    _,iv=np.unique(t,axis=0,return_inverse=True)
    order,by=grouped_target_indices(iv)
    for k,_,ix,p in neighbours(x,t,w,cells):
        start,count=by[k];jj=order[start:start+count]
        out["ok"][jj]=True;out["pred"][jj]=p@ph[ix]
        out["expected_climate"][jj]=p@x[ix]
        out["donor_records"][jj]=len(ix);out["donor_cells"][jj]=len(np.unique(cells[ix]))
        out["donor_eff"][jj]=1/(p@p)
        out["dgeo_match"][jj]=R.km(cKDTree(xyz[ix]).query(tz[jj],k=1)[0])
        for h in range(3):
            known=ec_src[ix,h]!=ECO.MISSING
            if not known.any():continue
            for lab in np.unique(ec_tar[jj,h]):
                if lab==ECO.MISSING:continue
                use=jj[ec_tar[jj,h]==lab]
                out["donor_same"][use,h]=p[ec_src[ix,h]==lab].sum()/p[known].sum()
        for j in range(0,len(jj),max(16,min(256,2000000//len(ix)))):
            step=max(16,min(256,2000000//len(ix)));q=jj[j:j+step]
            d=cdist(z[q],y[ix],"sqeuclidean")
            # Gaussian log density with stable log-sum-exp; no evaluation outcome in donor choice.
            from scipy.special import logsumexp
            out["loss"][q]=-logsumexp(-.5*d/H**2+np.log(p)[None,:],axis=1)+3*np.log(H*np.sqrt(2*np.pi))
    if out["ok"].any():
        v=out["pred"][out["ok"],3:12].reshape(-1,3,3)
        np.testing.assert_allclose(v.sum(2),1,atol=1e-10)
    return out

def original_local(f,lab,reg=None):
    if reg is None:reg=R.region(f)
    blocks=R.block(f)
    g=np.array([f"{a}:{b}" for a,b in zip(reg,blocks)])
    v=R.unit(f.latitude,f.longitude);keep=np.zeros(len(f),bool)
    for s in np.unique(reg):
        for k in (0,1):
            a=np.flatnonzero((reg==s)&(lab==k));b=np.flatnonzero((reg==s)&(lab==1-k))
            if len(a) and len(b):keep[a]=cKDTree(v[b]).query(v[a],k=1)[0]<=R.chord(R.LOCAL)+1e-12
    return g,D.both_classes(g,lab,keep&(lab>=0))

def weight_targets(f,lab,g,mask,mode):
    w=np.zeros(len(f))
    for s in np.unique(g[mask]):
        for k in (0,1):
            j=np.flatnonzero(mask&(g==s)&(lab==k))
            if not len(j):continue
            if mode=="equal_stratum":v=np.ones(len(j))
            else:v=E.weights(f.user_id.to_numpy()[j])
            w[j]=v/v.sum()
    return w

def ranges(v,w):
    ok=np.isfinite(v)&(w>0)
    if not ok.any():return dict(mean=np.nan,q10=np.nan,median=np.nan,q90=np.nan)
    v=v[ok];w=w[ok];ix=np.argsort(v,kind="stable");v=v[ix];w=w[ix]/w.sum()
    cc=np.cumsum(w)
    return dict(mean=float(w@v),q10=float(v[min(np.searchsorted(cc,.1),len(v)-1)]),
         median=float(v[min(np.searchsorted(cc,.5),len(v)-1)]),q90=float(v[min(np.searchsorted(cc,.9),len(v)-1)]))

def profile(meta,tar,lab,trans,mask,out):
    bl=R.block(tar);ones=np.ones(len(tar))
    for k in (0,1):
        use=mask&(lab==k);ok=use&trans["ok"]
        out["support"].append(dict(**meta,climate_class=k,records=int(use.sum()),supported=int(ok.sum()),
           fraction=float(ok.sum()/use.sum()) if use.any() else np.nan,blocks=len(np.unique(bl[ok])),
           cells=len(np.unique(cellids(tar.loc[ok]))) if ok.any() else 0,
           observers=tar.loc[ok,"user_id"].nunique()))
        for key,v in zip(DIST_NAMES,(trans["dgeo"],trans["dc"],trans["dgeo_match"])):
            out["distances"].append(dict(**meta,climate_class=k,metric=key,records=int(use.sum()),**ranges(v,ones*use)))
        for key,v in (("donor_records",trans["donor_records"]),("donor_cells",trans["donor_cells"]),("donor_effective_n",trans["donor_eff"])):
            out["distances"].append(dict(**meta,climate_class=k,metric=key,records=int(ok.sum()),**ranges(v,ones*ok)))
        for h,key in enumerate(CTX_NAMES):
            known=use&trans["context_known"][:,h]
            ok2=ok&np.isfinite(trans["donor_same"][:,h])
            out["context"].append(dict(**meta,climate_class=k,level=key,records=int(use.sum()),known=int(known.sum()),
               same_reference_fraction=float(np.mean(trans["context_same"][known,h])) if known.any() else np.nan,
               donor_context_known=int(ok2.sum()),
               mean_same_context_donor_mass=float(np.mean(trans["donor_same"][ok2,h])) if ok2.any() else np.nan))

def local_compare(meta,tar,lab,g,base,trans,obs,clim,out,seed,support_override=None):
    available=trans["ok"] if support_override is None else support_override&trans["ok"]
    # Recheck the historical proximity criterion on retained records, not
    # merely within the old stratum. Report how much support is lost.
    pre=D.both_classes(g,lab,base&available)
    ix=np.flatnonzero(pre);final=np.zeros(len(tar),bool)
    if len(ix):
        _,re=original_local(tar.iloc[ix],lab[ix])
        final[ix[re]]=True
    final=D.both_classes(g,lab,final)
    bl=R.block(tar);n=[int((final&(lab==k)).sum()) for k in (0,1)]
    nb=len(np.unique(bl[final]));ns=len(np.unique(g[final]))
    status="estimated" if min(n)>=MIN_TARGET and nb>=MIN_BLOCKS else "insufficient_support"
    out["local_support"].append(dict(**meta,original_analogous=int((base&(lab==0)).sum()),
         original_novel=int((base&(lab==1)).sum()),donor_eligible_analogous=int((pre&(lab==0)).sum()),
         donor_eligible_novel=int((pre&(lab==1)).sum()),analogous=n[0],novel=n[1],
         strata=ns,blocks=nb,status=status))
    if min(n)==0:return final,status
    # Equal class and stratum; all intervals conditional on fixed donor library
    # and target support. Suppress inference when predeclared gate fails.
    for mode in ("equal_stratum","equal_stratum_observer"):
        w=weight_targets(tar,lab,g,final,mode)
        ss=np.unique(g[final]);bb=[]
        arr=[]
        for s in ss:
            groups=[final&(g==s)&(lab==k) for k in (0,1)]
            a,b=groups
            va,vb=[w[q]@obs[q] for q in groups]
            ea,eb=[w[q]@trans["pred"][q] for q in groups]
            arr.append(np.stack((va,vb,ea,eb,vb-va,eb-ea,(vb-va)-(eb-ea),va-ea)))
            bb.append(int(bl[a][0]))
        arr=np.stack(arr);bb=np.asarray(bb)
        for j,e in enumerate(ENDPOINTS):
            for h,metric in enumerate(("observed_analogous","observed_novel","expected_analogous",
              "expected_novel","observed_delta","expected_delta","residual_delta","analogous_range_gap")):
                z=E.estimate(arr[:,h,j],bb,np.ones(len(bb)),seed)
                if status!="estimated":z.update(lo=np.nan,hi=np.nan)
                out["local_contrast"].append(dict(**meta,weight=mode,endpoint=e,metric=metric,
                      status=status,strata=len(ss),**z))
        for k in (0,1):
            use=final&(lab==k);ww=w[use]/w[use].sum()
            for j,axis in enumerate(A.AXES):
                delta=clim[use,j]-trans["expected_climate"][use,j]
                out["balance"].append(dict(**meta,weight=mode,climate_class=k,axis=axis,
                     records=int(use.sum()),signed_mean=float(ww@delta),mean_abs=float(ww@abs(delta)),
                     max_abs=float(abs(delta).max())))
    return final,status

def analogue_only(meta,tar,lab,g,base,trans,obs,out,seed):
    # If the strict novel contrast lacks support, retain the identifiable
    # analogous range contrast without treating it as a replacement for R4.
    keep=base&(lab==0)&trans["ok"];bl=R.block(tar)
    if not keep.any():return
    groups=np.unique(g[keep]);bb=[]
    for mode in ("equal_stratum","equal_stratum_observer"):
        rr=[];bb=[]
        for s in groups:
            j=np.flatnonzero(keep&(g==s))
            w=np.ones(len(j))/len(j) if mode=="equal_stratum" else E.weights(tar.user_id.to_numpy()[j])
            rr.append(w@(obs[j]-trans["pred"][j]));bb.append(bl[j[0]])
        rr=np.array(rr);bb=np.array(bb)
        ok=keep.sum()>=MIN_TARGET and len(np.unique(bb))>=MIN_BLOCKS
        for j,e in enumerate(ENDPOINTS):
            z=E.estimate(rr[:,j],bb,np.ones(len(bb)),seed)
            if not ok:z.update(lo=np.nan,hi=np.nan)
            out["analogue_range_gap"].append(dict(**meta,weight=mode,endpoint=e,target_records=int(keep.sum()),
                   strata=len(groups),status="estimated" if ok else "insufficient_support",**z))

def density_contrast(meta,src,tar,x,t,y,z,cut,sw,lab,g,mask,mode,out,seed):
    """Continuous density of four distributions on identical target support.
    Donor contribution matrix by target dependence block; donor library
    fixed. No target phenotype influences donor selection."""
    if min(int((mask&(lab==k)).sum()) for k in (0,1))<MIN_TARGET:return
    ids=np.unique(R.block(tar)[mask]);bl=R.block(tar);nc=len(ids)
    if nc<MIN_BLOCKS:return
    w=weight_targets(tar,lab,g,mask,mode)
    donors=np.zeros((len(src),nc*2));target=tar.loc[mask];tx=t[mask];tw=w[mask]
    tl=lab[mask];tb=bl[mask];z0=z[mask];cells=cellids(src)
    _,iv=np.unique(tx,axis=0,return_inverse=True);order,by=grouped_target_indices(iv)
    for k,_,ix,p in neighbours(x,tx,sw,cells):
        start,count=by[k];jj=order[start:start+count]
        a=np.bincount(2*np.searchsorted(ids,tb[jj])+tl[jj],weights=tw[jj],minlength=nc*2)
        donors[ix]+=p[:,None]*a[None,:]
    tm=np.column_stack([np.bincount(np.searchsorted(ids,tb[tl==k]),weights=tw[tl==k],minlength=nc) for k in (0,1)])
    np.testing.assert_allclose(donors.sum(0).reshape(nc,2),tm,atol=1e-8)
    dm=donors.reshape(len(src),nc,2).sum(1);dm/=dm.sum(0)
    rng=np.random.default_rng(seed)
    qs=[]
    for k in (0,1):qs.append(P.proposal(z0[tl==k],tw[tl==k],NQ,rng))
    for k in (0,1):qs.append(P.proposal(y,dm[:,k],NQ,rng))
    q=np.vstack(qs)
    # Exact mixture kernel contributions; grouped target-block weights, not
    # cell medians. Use chunks to bound memory.
    def kernel(a,weight):
        ans=np.empty((len(q),weight.shape[1]));const=(H*np.sqrt(2*np.pi))**(-3)
        step=max(16,min(256,2000000//len(a)))
        for j in range(0,len(q),step):
            v=cdist(q[j:j+step],a,"sqeuclidean");v*=(-.5/H**2);np.exp(v,out=v)
            ans[j:j+step]=const*(v@weight)
        return ans
    targetw=np.zeros((len(z0),nc*2));targetw[np.arange(len(z0)),2*np.searchsorted(ids,tb)+tl]=tw
    ia=kernel(z0,targetw).reshape(len(q),nc,2);na=kernel(y,donors).reshape(len(q),nc,2)
    A0=ia.sum(1)/tm.sum(0);B0=na.sum(1)/tm.sum(0)
    ref=(A0.sum(1)+B0.sum(1))/4
    assert np.all(ref>0)
    def stats(a,b,p):
        a=a/np.mean(a/p[:,None],axis=0);b=b/np.mean(b/p[:,None],axis=0)
        di=a[:,1]-a[:,0];dn=b[:,1]-b[:,0];res=di-dn
        # Half L1 of a signed contrast-of-contrasts can exceed 1. Not a TV
        # between two distributions, not an additive causal decomposition.
        return dict(observed_TV=.5*np.mean(abs(di)/p),expected_TV=.5*np.mean(abs(dn)/p),
             residual_half_L1=.5*np.mean(abs(res)/p),analogous_range_TV=.5*np.mean(abs(a[:,0]-b[:,0])/p),
             novel_range_TV=.5*np.mean(abs(a[:,1]-b[:,1])/p))
    pt=stats(A0,B0,ref)
    Wb=np.random.default_rng(seed+1).multinomial(nc,np.full(nc,1/nc),size=BOOT)
    vals=[]
    for b in Wb:
        m=b@tm
        if min(m)<=0:vals.append({});continue
        vals.append(stats(np.einsum("qbk,b->qk",ia,b)/m,np.einsum("qbk,b->qk",na,b)/m,ref))
    P.mass_rows(out["density"],dict(**meta,weight=mode,blocks=nc,analogous=int((tl==0).sum()),novel=int((tl==1).sum())),pt,vals,True)
    for h in (0,1):
        ix=np.concatenate([np.arange(k*NQ+h*NQ//2,k*NQ+(h+1)*NQ//2) for k in range(4)])
        out["mc_halves"].append(dict(**meta,weight=mode,half=h+1,**stats(A0[ix],B0[ix],ref[ix])))

def core_density(tr,edges,en,occ):
    # Exact historical record-weight PCA-env density, training occurrences
    # only, with fixed native available-background frame.
    def hist(f,w):
        p=tr(f);return np.histogram2d(p[:,0],p[:,1],bins=edges,weights=w/w.sum())[0]
    a=gaussian_filter(hist(en,en._area_weight.to_numpy(float)),1.5,mode="constant")
    b=hist(occ,np.ones(len(occ)));assert b.sum()>=.80
    b=gaussian_filter(b,1.5,mode="constant");floor=max(a.max()*.0001,1e-12)
    z=b/np.maximum(a,floor);z[a<floor]=0
    assert z.sum()>0
    return z/z.sum()

def repertoire(meta,src,tar,y,z,out,seed):
    if min(len(src),len(tar))<MIN_TARGET:return
    o={"probability":[],"mc_halves":[]}
    P.r3_density(meta["species"],"trait3",y,z,src,tar,seed,o)
    for row in o["probability"]:
        if row["metric"] in ("overlap","HDR_volume_shared_fraction","comparison_mass_in_native_HDR","HDR_volume_ratio"):
            out["repertoire"].append(dict(**{k:v for k,v in row.items() if k not in ("section","species")},**meta))

def distance_keys(T):
    # Fixed outcome-free bins from legacy 100 km local support, Wendland
    # 900/2000 km radii and broad long-distance diagnostics. No fitted bins.
    return np.column_stack((np.searchsorted(GEO_EDGES,T["dgeo"],side="right")-1,
         np.searchsorted(CLIM_EDGES,T["dc"],side="right")-1,T["ok"].astype(int)))

def context_keys(T,lev):
    z=T["context_same"][:,lev]
    return np.where(np.isfinite(z),z,-1).astype(int)

def compare_distance_support(sp,actual,pseudos,out,seed):
    # Equalize comparison on overlapping distance bins and climate support
    # status; only report conditional descriptive contrasts on common bins.
    # Context strata reported separately so missing polygon source cannot
    # silently change the primary cohort.
    for dimension in ("distance_only","distance_biome","distance_realm","distance_ecoregion"):
        lvl={"distance_biome":1,"distance_realm":2,"distance_ecoregion":0}.get(dimension)
        def combine(v):
            T=v["T"];key=distance_keys(T)
            if lvl is not None:key=np.column_stack((key,context_keys(T,lvl)))
            key=np.array(["/".join(map(str,row)) for row in key])
            return key
        ak=combine(actual);pk=np.concatenate([combine(q) for q in pseudos])
        a0=actual["lab"]==1;p0=np.concatenate([q["lab"]==1 for q in pseudos])
        if lvl is not None:
            a0 &= np.isfinite(actual["T"]["context_same"][:,lvl])
            p0 &= np.concatenate([np.isfinite(q["T"]["context_same"][:,lvl]) for q in pseudos])
        ab=R.block(actual["tar"]);pb=np.concatenate([R.block(q["tar"]) for q in pseudos])
        common=[];aa=0;pp=0
        for k in np.union1d(ak[a0],pk[p0]):
            a=a0&(ak==k);b=p0&(pk==k)
            if a.sum()>=MIN_TARGET and b.sum()>=MIN_TARGET:common.append(k);aa+=a.sum();pp+=b.sum()
            out["distance_comparability"].append(dict(species=sp,dimension=dimension,bin=k,
                actual_novel=int(a.sum()),pseudo_novel=int(b.sum()),actual_blocks=len(np.unique(ab[a])),
                pseudo_blocks=len(np.unique(pb[b])),common=bool(a.sum()>=MIN_TARGET and b.sum()>=MIN_TARGET)))
        akeep=a0&np.isin(ak,common);pkeep=p0&np.isin(pk,common)
        # Distinct geography supports, not true randomization or independent
        # introductions. Strict donor score only; no inference outside support.
        loss_a=actual["T"]["loss"]+actual["jac"]
        loss_p=np.concatenate([q["T"]["loss"]+q["jac"] for q in pseudos])
        good=[]
        for k in common:
            a=akeep&(ak==k)&np.isfinite(loss_a);b=pkeep&(pk==k)&np.isfinite(loss_p)
            if min(a.sum(),b.sum())>=MIN_TARGET:
                good.append((k,a,b))
        na=sum(int(a.sum()) for _,a,b in good);np0=sum(int(b.sum()) for _,a,b in good)
        ga=np.logical_or.reduce([a for _,a,b in good]) if good else np.zeros(len(ak),bool)
        gp=np.logical_or.reduce([b for _,a,b in good]) if good else np.zeros(len(pk),bool)
        nb1=len(np.unique(ab[ga]));nb2=len(np.unique(pb[gp]))
        status="descriptive_common_support" if good and min(nb1,nb2)>=MIN_BLOCKS else "insufficient_support"
        av=np.mean([loss_a[a].mean() for _,a,b in good]) if good else np.nan
        pv=np.mean([loss_p[b].mean() for _,a,b in good]) if good else np.nan
        out["distance_summary"].append(dict(species=sp,dimension=dimension,actual_novel=int(a0.sum()),
             pseudo_novel=int(p0.sum()),actual_common=int(aa),pseudo_common=int(pp),common_bins=len(common),
             actual_strict_common=na,pseudo_strict_common=np0,actual_strict_blocks=nb1,pseudo_strict_blocks=nb2,
             score_bins=len(good),actual_logscore=av,pseudo_logscore=pv,difference=av-pv,status=status))
        # No post hoc alternative matching if context/geographic support fails.

def species(sp,f,env,ref_ids,out,index):
    cf=f.dropna(subset=list(A.AXES))
    sn0,si0=[cf.loc[cf.range_state==k] for k in A.RANGES]
    en=env[env._range=="native"];ei=env[env._range=="introduced"]
    rn,ri=[cf.loc[(cf.range_state==k)&cf.obs_id.isin(ref_ids)] for k in A.RANGES]
    tr,edges,on,oi=N._pca_env_2d(en,ei,rn,ri,return_grid=True)
    np.testing.assert_allclose(1-abs(on-oi).sum()/2,F.OLD_D[sp],atol=1e-5)
    nat,inv=F.raw_pca(tr,edges,en,ei,sn0,si0)["records"]
    sn,si=[R.eligible(f.loc[f.range_state==k]) for k in A.RANGES]
    assert (len(sn),len(si))==F.COUNTS[sp]
    lab=F.labels(si,tr,edges,nat,inv,"core95")
    assert tuple(int((lab==k).sum()) for k in (0,1,-1))==P.P.EXPECTED[sp]
    full,spec=source_specs(sp,sn,si);n=len(sn)
    xyz,ecoreceipt=ECO.assign(full,ECO_ROOT)
    out["ecoregion_coverage"].append(dict(species=sp,status=ecoreceipt["status"],native_records=n,
         introduced_records=len(si),native_assigned=int((xyz[:n,0]!=ECO.MISSING).sum()),
         introduced_assigned=int((xyz[n:,0]!=ECO.MISSING).sum())))
    for k,fr,eco in (("native",sn,xyz[:n]),("introduced",si,xyz[n:])):
        for j,level in enumerate(CTX_NAMES):
            for e in np.unique(eco[:,j]):
                ix=eco[:,j]==e
                # Region-level aggregate only, no exact coordinates.
                out["ecoregion_roster"].append(dict(species=sp,range=k,level=level,context=str(e),
                     records=int(ix.sum()),blocks=len(np.unique(R.block(fr)[ix]))))
    x0=full[list(A.AXES)].to_numpy(float);y0=full[R.cols()].to_numpy(float)
    x=(x0-x0[:n].mean(0))/x0[:n].std(0);y=(y0-y0[:n].mean(0))/y0[:n].std(0)
    cut=np.quantile(y[:n],[.2,.8],axis=0);obs=profiles(y[n:],cut)
    g,base=original_local(si,lab)
    count=tuple(int((base&(lab==k)).sum()) for k in (0,1))
    expect={"Cirsium arvense":(6689,6547),"Cirsium vulgare":(9705,7184)}
    assert count==expect[sp],("R4_SUPPORT_DRIFT",sp,count)
    T={};seed=SEED+1000*index
    for name,s in spec.items():
        meta=dict(species=sp,comparison="actual_introduced",fold=-1,source=name,scope="all")
        if s is None:
            out["local_support"].append(dict(**meta,status="source_insufficient"));continue
        ii,w=s;src=full.iloc[ii]
        if name=="north_america_bridgehead":
            # Historical bridgehead target windows only; not a native donor.
            allowed=np.isin(destination(si,sp),("australia_window","new_zealand_window") if sp=="Cirsium arvense" else ("japan_window",))
        else:allowed=np.ones(len(si),bool)
        trans=transport(src,si,x[ii],x[n:],y[ii],y[n:],cut,w,xyz[ii],xyz[n:])
        trans["ok"] &= allowed
        T[name]=trans
        profile(meta,si,lab,trans,allowed,out)
        final,status=local_compare(meta,si,lab,g,base&allowed,trans,obs,x[n:],out,seed)
        analogue_only(meta,si,lab,g,base&allowed,trans,obs,out,seed)
        if name=="native_all":
            count=int(((lab==1)&trans["ok"]).sum())
            expected={"Cirsium arvense":2746,"Cirsium vulgare":631}[sp]
            assert count==expected,("SOURCE_SUPPORT_DRIFT",sp,count)
            for mode in ("equal_stratum","equal_stratum_observer"):
                density_contrast(meta,src,si,x[ii],x[n:],y[ii],y[n:],cut,w,lab,g,final,mode,out,seed)
        print(sp,name,"strict novel",int(((lab==1)&trans["ok"]).sum()),"local",status,flush=True)
    if all(k in T for k in PRIMARY):
        common=np.logical_and.reduce([T[k]["ok"] for k in PRIMARY])
        for name in PRIMARY:
            meta=dict(species=sp,comparison="actual_introduced",fold=-1,source=name,scope="common_all_four_sources")
            local_compare(meta,si,lab,g,base,T[name],obs,x[n:],out,seed,support_override=common)
    actual=dict(tar=si,lab=lab,T=T["native_all"],jac=0.)
    pseudos=[];fold=W.folds(E.geo(sn));bl=R.block(sn)
    # Reference is from the two training native folds, with training climate
    # occurrences only. Full native background fixed as in the lock.
    for k in range(3):
        te=fold==k;train=~te;src=sn.loc[train].reset_index(drop=True);tar=sn.loc[te].reset_index(drop=True)
        assert not set(R.block(src))&set(R.block(tar))
        occ=sn0.loc[np.isin(R.block(sn0),np.unique(bl[train]))]
        assert len(occ)>=100
        ref=core_density(tr,edges,en,occ);ll=R.classify(tar,tr,edges,ref)
        xx=x0[:n];yy=y0[:n]
        a,b=F.zscale(xx[train],xx[te]);u,v=F.zscale(yy[train],yy[te])
        c=np.quantile(u,[.2,.8],axis=0);w=cellweights(src)
        trans=transport(src,tar,a,b,u,v,c,w,xyz[:n][train],xyz[:n][te])
        meta=dict(species=sp,comparison="native_pseudo_introduction",fold=k,source="native_training_folds",scope="all")
        profile(meta,tar,ll,trans,np.ones(len(tar),bool),out)
        gg,bb=original_local(tar,ll);ob=profiles(v,c)
        final,status=local_compare(meta,tar,ll,gg,bb,trans,ob,b,out,seed+k+100)
        analogue_only(meta,tar,ll,gg,bb,trans,ob,out,seed+k+100)
        for mode in ("equal_stratum","equal_stratum_observer"):
            density_contrast(meta,src,tar,a,b,u,v,c,w,ll,gg,final,mode,out,seed+k+100)
        use=ll==1
        # Repertoire overlap on all heldout novel native observations:
        # reference-size dependence explicitly retained, not an equivalence test.
        if use.sum()>=MIN_TARGET:
            repertoire(meta,src,tar.loc[use],u,v[use],out,seed+k+500)
        jac=float(np.log(yy[train].std(0)/yy.std(0)).sum())
        pseudos.append(dict(tar=tar,lab=ll,T=trans,jac=jac))
        print(sp,"native pseudo fold",k,"native train",len(src),"target",len(tar),"novel",int(use.sum()),"local",status,flush=True)
    compare_distance_support(sp,actual,pseudos,out,seed)

def self_test():
    rng=np.random.default_rng(12)
    f=pd.DataFrame(dict(latitude=np.repeat([0.,1.,2.,3.],8),longitude=np.repeat([0.,1.,2.,3.],8),user_id=[str(i) for i in range(32)]))
    t=f.iloc[:5].copy();x=rng.normal(scale=.01,size=(32,5));z=np.zeros((5,5))
    y=rng.normal(size=(32,3));q=rng.normal(size=(5,3))
    ec=np.full((32,3),"A",object);et=np.full((5,3),"B",object);et[:2]="A"
    cut=np.quantile(y,[.2,.8],axis=0);w=cellweights(f)
    a=transport(f,t,x,z,y,q,cut,w,ec,et)
    assert a["ok"].all()
    np.testing.assert_allclose(a["pred"],np.broadcast_to(w@profiles(y,cut),a["pred"].shape))
    np.testing.assert_allclose(a["donor_same"][:2],1);np.testing.assert_allclose(a["donor_same"][2:],0)
    b=transport(f,t,x,z,y,q+9,cut,w,ec,et)
    np.testing.assert_allclose(a["pred"],b["pred"]);assert not np.allclose(a["loss"],b["loss"])
    c=transport(f,t,x,z+10,y,q,cut,w,ec,et);assert not c["ok"].any()
    # Two cells and >20 records are still insufficient.
    ff=f.copy();ff["latitude"]=np.repeat([0.,1.],16);ff["longitude"]=0.
    c=transport(ff,t,x,z,y,q,cut,cellweights(ff),ec,et);assert not c["ok"].any()
    print("PASS donor caliper/cell support, context, continuous prediction and outcome-invariance checks",flush=True)

def main():
    OUT.mkdir(parents=True,exist_ok=True)
    auth=A.authority_source((A.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=A.ROOT/"private/rasters")
    measured=A.load_three_axis(A.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[c for c in measured if c!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    out={k:[] for k in ("support","distances","context","local_support","local_contrast","balance","analogue_range_gap",
         "density","mc_halves","repertoire","ecoregion_coverage","ecoregion_roster","distance_comparability","distance_summary")}
    for i,(sp,f) in enumerate(wild.groupby("taxon_name",sort=True)):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        species(sp,f.sort_values("obs_id",kind="stable"),env,ref_ids,out,i)
    for name,rows in out.items():
        df=pd.DataFrame(rows);assert not set(df)&{"obs_id","user_id","latitude","longitude","accepted_key"}
        df.to_csv(OUT/(name+".csv"),index=False)
        if name in ("support","local_support","ecoregion_coverage","distance_summary"):print(name+"\n"+df.to_string(index=False),flush=True)
        if name=="local_contrast" and len(df):
            print(df[(df.endpoint=="chroma_low")&df.metric.isin(("observed_delta","expected_delta","residual_delta"))].to_string(index=False),flush=True)
    p=ECO_ROOT/"source_receipt.json"
    receipt=json.loads(p.read_text()) if p.exists() else dict(status="NOT_AVAILABLE")
    (OUT/"ecoregion_source_receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",source="authenticated original S2",
         comparison="strict empirical native donors and original native pseudo folds",historical_support_replayed=True,
         fixed_native_core95=True,caliper=A.CALIPER,max_axis=A.MAX_AXIS,min_donors=MIN_DONORS,min_cells=MIN_CELLS,
         local_min_records=MIN_TARGET,local_min_blocks=MIN_BLOCKS,ecoregion_source=receipt["status"],
         geographic_bins_km=[0,100,900,2000,5000,10000,"inf"],climate_RMS_bins=[0,A.CALIPER,1,2,"inf"],
         no_causal_claim=True,conditional_target_block_intervals=True,no_new_p_values=True,aggregate_only=True),indent=2)+"\n")
if __name__=="__main__":
    if "--self-test" in sys.argv:self_test()
    else:main()
