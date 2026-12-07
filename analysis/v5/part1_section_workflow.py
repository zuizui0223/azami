"""Integrated native Part I section design; all endpoints, not selected positives.

The section map enters before fixed rarefactions, aggregation, nulls and fits.
Known historical concepts only. Unknown labels are never a section.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
from analysis.v4.s1_climate_trait_hypervolume import load_source,geo_aggregate,standardise_cells
from analysis.v4 import s1_h3_climate_analogue_alignment as h
from analysis.v5 import part1_bidirectional_distance as bd
from analysis.v5 import part1_climate_axes_context as ca
from analysis.v5.config_convergence import expected_distances
from analysis.v5.part1_section_integration import resolve,matrices,flatcov,cov,residual_cov
from analysis.v5.part1_section_reanalysis import node_weights
from analysis.v5.part1_all_community_sensitivity import aggregate,solve,interval,BREF,THRESH

MAP=Path("analysis/v5/taxonomy/section_regional_explicit_v3.csv")
ROOT=Path("analysis/v5/results")
EXTRA=bd.EXTRA
DRAWS=24
BOOT=1999
SIGNED_BOOT=499
PERM=499
MIN_SECTION=3
MIN_TAXA=8
MIN_GROUPS=10
TRAITS=("angle","chroma","outline")
OUT=("joint",)+TRAITS
AXES=ca.AXES
METRICS=("joint","angle_part","chroma_part","outline_part","angle_alone","chroma_alone","outline_alone")
UV=np.triu_indices(8,1)
CROSS=np.indices((8,8)).reshape(2,-1)

def design(lab):
    lab=np.asarray(lab)
    mapped=lab!="unmapped"
    counts={s:int((lab==s).sum()) for s in np.unique(lab[mapped])}
    supported=np.array([counts.get(s,0)>=MIN_SECTION for s in lab])
    inverse=np.array([1/counts[s] if counts.get(s,0)>=MIN_SECTION else 0. for s in lab])
    scopes={"all_reference":np.ones(len(lab)), "mapped":mapped.astype(float),
            "supported":supported.astype(float),"section_weighted":inverse}
    for s in counts:
        scopes["section:"+s]=(lab==s).astype(float)
    return scopes,counts

def pair_factor(node,a,b,within):
    return node[...,a] if within else node[...,a]*node[...,b]

def scopes_for(lab,a,b,within,base):
    out=dict(base)
    if not within:
        # Explicit section-pair moderator. No invented section for unknowns.
        for s in sorted(set(lab[a])|set(lab[b])):
            if s=="unmapped":continue
            for t in sorted(set(lab[a])|set(lab[b])):
                if t=="unmapped" or t<s:continue
                ok=((lab[a]==s)&(lab[b]==t))|((lab[a]==t)&(lab[b]==s))
                if ok.any():out["pair:"+s+"|"+t]=ok.astype(float)
        # Cross-sector "section:x" implies both taxa in that section.
    return out

def group_weights(scope,factor,a,b,within,node):
    if scope.startswith("pair:"):
        return pair_factor(node,a,b,within)*factor[None,:]
    return pair_factor(node*factor[None,:],a,b,within)

def adequate(a,b,mask,ng=MIN_GROUPS,nt=MIN_TAXA):
    return int(mask.sum())>=ng and len(np.unique(np.r_[a[mask],b[mask]]))>=nt

def wmean(X,w):
    w=np.asarray(w,float)
    den=w.sum(-1)
    z=np.divide(w,den[...,None],out=np.zeros_like(w),where=den[...,None]>0)
    out=np.einsum("...g,g...->...",z,X) if False else z@X.reshape(len(X),-1)
    return out.reshape(w.shape[:-1]+X.shape[1:])

def fit_moments(xx,xy,yy,W):
    M=np.zeros((len(xx),xx.shape[1]+yy.shape[1],xx.shape[1]+yy.shape[1]))
    p=xx.shape[1];k=yy.shape[1]
    M[:,:p,:p]=xx;M[:,:p,p:]=xy;M[:,p:,:p]=xy.transpose(0,2,1)
    for t in range(k):M[:,p+t,p+t]=yy[:,t]
    A=aggregate(M,W)
    b=solve(A,p,k)
    sd=np.sqrt(np.maximum(np.diagonal(A[:,:p,:p],axis1=1,axis2=2),0))
    sy=np.sqrt(np.maximum(np.diagonal(A[:,p:,p:],axis1=1,axis2=2),0))
    v=np.divide(b*sd[:,:,None],sy[:,None,:],out=np.full_like(b,np.nan),where=sy[:,None,:]>0)
    return b,v,sd,sy,A[0]

def record(deg,variant,module,level,scope,family,term,endpoint,v,boot,a,b,keep,**extra):
    rr=interval(np.asarray(v,float),boot)
    return dict(degrees=deg,variant=variant,module=module,level=level,scope=scope,family=family,
      term=term,endpoint=endpoint,taxa=len(np.unique(np.r_[a[keep],b[keep]])),groups=int(keep.sum()),
      **rr,status="estimated" if np.isfinite(rr["lo"]) else "insufficient_support",**extra)

def pca_stage(deg,variant,taxa,lab,scopes,rows):
    mu=np.stack([np.column_stack([t["x"],t["y"]]).mean(0) for t in taxa])
    Y=np.stack([t["y"].mean(0) for t in taxa])
    V=np.stack([cov(t["y"],np.full(len(t["y"]),1/len(t["y"]))) for t in taxa])
    for s,w in scopes.items():
        keep=w>0
        if keep.sum()<2:continue
        f=w[keep]/w[keep].sum()
        total=np.einsum("g,gij->ij",f,V[keep])+cov(Y[keep],f)
        ev,U=np.linalg.eigh(total)
        for j in range(3):
            u=U[:,2-j];u*=np.sign(u[np.argmax(abs(u))])
            rows.append(dict(degrees=deg,variant=variant,scope=s,taxa=int(keep.sum()),pc=j+1,
               fraction=ev[2-j]/ev.sum(),angle_loading=u[0],chroma_loading=u[1],outline_loading=u[2]))

def poly_moments(taxa,within):
    n=len(taxa);sector=np.array([t["sector"] for t in taxa])
    a,b=bd.groups_for(sector,within);u,v=UV if within else CROSS
    mats={m:np.zeros((len(a),7,7)) for m in ("binary","continuous")}
    info=np.zeros(len(a),int)
    rng=np.random.default_rng(20261109)
    for _ in range(DRAWS):
        ix=[rng.choice(len(t["x"]),8,replace=False) for t in taxa]
        x,y,g=(np.stack([t[k][i] for t,i in zip(taxa,ix)]) for k in ("x","y","geo"))
        dx=np.linalg.norm(x[a[:,None],u]-x[b[:,None],v],axis=2)
        df=np.abs(y[a[:,None],u]-y[b[:,None],v]);Y=np.concatenate([np.linalg.norm(df,axis=2,keepdims=True),df],axis=2)
        l=np.log1p(bd.great_circle(g[a[:,None],u],g[b[:,None],v])/100)
        ind=(dx>THRESH).astype(float);info+=np.ptp(ind,axis=1)>0
        for m,d in (("binary",ind),("continuous",dx)):
            Z=np.concatenate([np.stack([d,l,l*l],axis=2),Y],axis=2);Z-=Z.mean(1,keepdims=True)
            mats[m]+=np.einsum("nki,nkj->nij",Z,Z)/len(u)/DRAWS
    return a,b,mats,info

def distance_stage(deg,taxa,lab,scopes,rows,context_rows,diagnostics):
    sector=np.array([t["sector"] for t in taxa])
    ref=pd.read_csv(ROOT/"part1_bidirectional_distance/part1_distance_log_rounded.csv")
    refax=pd.read_csv(ROOT/"part1_bidirectional_distance/part1_climate_axes_context_tests_log_precision.csv")
    for within in (True,False):
        level="within_taxon" if within else "cross_sector_taxon_pair"
        b=bd.assemble(taxa,within);c=ca.assemble(taxa,within);a,j,P,info=poly_moments(taxa,within)
        np.testing.assert_array_equal(a,b["i"]);np.testing.assert_array_equal(j,b["j"])
        np.testing.assert_array_equal(a,c["i"]);np.testing.assert_array_equal(j,c["j"])
        node=node_weights(lab,BOOT,202612072+deg)
        original=bd.taxon_weights(sector,BOOT,np.random.default_rng(bd.SEED))
        scope_factors=scopes_for(lab,a,j,within,scopes)
        for s,factor in scope_factors.items():
            W=group_weights(s,factor,a,j,within,original if s=="all_reference" else node)
            keep=W[0]>0;good=adequate(a,j,keep)
            if s=="all_reference":good=bd.support(a,j,keep)
            # Complete 3 effects × 4 endpoints, both geographic calipers.
            _,V,_,_,_=fit_moments(b["xx"],b["xy"],b["yy"],W)
            if not good:V[:]=np.nan
            for k,term in enumerate(bd.EFFECTS[:2]):
                for t,out in enumerate(OUT):
                    v=V[:,k,t]
                    if s=="all_reference":
                        r=ref[(ref.degrees==deg)&(ref.level==level)&(ref.effect==term)&(ref.endpoint==out)]
                        np.testing.assert_allclose(v[0],r.estimate.iloc[0],atol=1e-6,rtol=0)
                    rows.append(record(deg,"seasonal5","distance",level,s,"distance_joint" if t==0 else "distance_components",term,out,v,BOOT,a,j,keep))
            for name,ok,key in [("analogue_minus_control",b["ok"],"ac"),("analogue_minus_control_tight",b["ok_tight"],"ac_tight")]:
                mask=keep&ok
                WW=W*ok[None,:];v=wmean(np.nan_to_num(b[key]),WW)
                v[WW.sum(1)==0]=np.nan
                if not (bd.support(a,j,mask) if s=="all_reference" else adequate(a,j,mask)):v[:]=np.nan
                for t,out in enumerate(OUT):
                    if s=="all_reference" and name=="analogue_minus_control":
                        r=ref[(ref.degrees==deg)&(ref.level==level)&(ref.effect==name)&(ref.endpoint==out)]
                        if np.isfinite(r.estimate.iloc[0]):np.testing.assert_allclose(v[0,t],r.estimate.iloc[0],atol=1e-6,rtol=0)
                    fam=("distance_joint" if t==0 else "distance_components") if name=="analogue_minus_control" else "tight_matching_"+("joint" if t==0 else "components")
                    rows.append(record(deg,"seasonal5","distance",level,s,fam,name,out,v[:,t],BOOT,a,j,mask))
            # Original polynomial geography-controlled B; all three traits also
            # estimated as component extensions, rather than selecting joint only.
            for name,M in P.items():
                G=aggregate(M,W);q=solve(G,3,4)
                if not good or (name=="binary" and not adequate(a,j,keep&(info>0))):q[:]=np.nan
                if s=="all_reference" and name=="binary":
                    np.testing.assert_allclose(q[0,0,0],BREF[deg,"within" if within else "cross"],atol=1e-8,rtol=0)
                for t,out in enumerate(OUT):
                    rows.append(record(deg,"seasonal5","geographic_polynomial",level,s,"geo_poly_"+("joint" if t==0 else "components"),name,out,q[:,0,t],BOOT,a,j,keep))
            # Complete axis and context models; original interactions, not only BIO15.
            for model,mat in c["mats"].items():
                raw,std,sd,sy,G=fit_moments(*mat,W)
                if model=="axis":effect=std[:,:5,:]
                else:
                    effect=np.divide(raw[:,7:12,:]*sd[:,0,None,None],sy[:,None,:],
                        out=np.full_like(raw[:,7:12,:],np.nan),where=sy[:,None,:]>0)
                if not good:effect[:]=np.nan
                p=mat[0].shape[1];D=np.sqrt(np.maximum(np.diag(G[:p,:p]),0))
                if (D>1e-10).all():
                    corr=G[:p,:p]/np.outer(D,D);condition=np.linalg.cond(corr)
                    vif=np.diag(np.linalg.inv(corr)).max() if condition<1e8 else np.nan
                else:condition=vif=np.nan
                diagnostics.append(dict(degrees=deg,level=level,scope=s,model=model,taxa=len(np.unique(np.r_[a[keep],j[keep]])),groups=int(keep.sum()),condition=condition,max_vif=vif))
                for k,axis in enumerate(AXES):
                    for t,out in enumerate(OUT):
                        v=effect[:,k,t]
                        if s=="all_reference":
                            r=refax[(refax.degrees==deg)&(refax.level==level)&(refax.model==model)&(refax.axis==axis)&(refax.endpoint==out)]
                            if np.isfinite(r.estimate.iloc[0]):np.testing.assert_allclose(v[0],r.estimate.iloc[0],atol=1e-6,rtol=0)
                        rows.append(record(deg,"seasonal5","axis_context",level,s,"axis_context_"+("joint" if t==0 else "components"),model+":"+axis,out,v,BOOT,a,j,keep))
                if model=="context":
                    for k,ax in enumerate(AXES):
                        for side in range(2):
                            n=c["cn"][:,k,side]
                            ok=keep&(n>=DRAWS)
                            if good and adequate(a,j,ok):
                                cm=c["cs"][ok,k,side]/n[ok,None]
                                center=np.average(cm,axis=0,weights=W[0,ok])
                                q=(raw[:,0,:]+np.einsum("bkt,k->bt",raw[:,7:12,:],center))*sd[:,0,None]/sy
                            else:center=np.full(5,np.nan);q=np.full((BOOT+1,4),np.nan)
                            for t,out in enumerate(OUT):
                                rr=record(deg,"seasonal5","conditional_context",level,s,"descriptive",ax+":"+("low" if side==0 else "high"),out,q[:,t],BOOT,a,j,ok,context_midpoint=center[k])
                                rr["p"]=np.nan
                                context_rows.append(rr)

def perm_rows(variant,deg,taxa,lab,scopes,indices,z,rows,configs,coverage,signed):
    width=taxa[0]["x"].shape[1];n=len(taxa);sector=np.array([t["sector"] for t in taxa])
    threshold=h.CLIMATE_ANALOG_Z*np.sqrt(width/3)
    rng=np.random.default_rng(20261109);streams=np.random.default_rng(20261110)
    prng=np.random.default_rng(20261111)
    maps=[np.array([prng.permutation(len(t["y"])) for _ in range(PERM)]) for t in taxa]
    # Original signed pair bootstrap + section-aware fixed composition.
    refnode=np.vstack([np.ones(n,int),np.random.default_rng(20261112).multinomial(n,np.full(n,1/n),size=SIGNED_BOOT)])
    node=node_weights(lab,SIGNED_BOOT,202612073+deg)
    sections=sorted(set(lab)-{"unmapped"});S=np.array([[float(x==s) for s in sections] for x in lab])
    primary=list(scopes)
    # Each actual named section pair is included, not only previously positive ones.
    ii,jj=bd.groups_for(sector,False)
    fullsc=scopes_for(lab,ii,jj,False,scopes)
    keys=list(fullsc)
    pscore={};cfg={};sacc={};svalid={};ssup={};cover={}
    from collections import defaultdict
    pscore=defaultdict(list);cfg=defaultdict(list);ssup=defaultdict(list)
    cover={s:{"all":set(),"analogue":set(),"groups":[],"near":[]} for s in keys}
    for rep in range(DRAWS):
        picks=[rng.choice(len(t["x"]),8,replace=False) for t in taxa]
        x,y=(np.stack([t[k][a] for t,a in zip(taxa,picks)]) for k in ("x","y"))
        cells=np.stack([ix[p] for ix,p in zip(indices,picks)])
        p,meta=h.matched_pairs(x,y,sector,threshold)
        if meta["status"]!="qualified":continue
        a,b=p["i"],p["j"];na=p["analog_n"];mask=p["mask"];g=len(a)
        # Whole-vector shuffle shared by all incident pairs and all metrics.
        seed=int(streams.integers(2**31))
        pp=np.argsort(np.random.default_rng(seed).random((PERM,n,8)),axis=2)
        diff=y[a,:,None,:]-y[b,None,:,:];total=p["d"]
        part=np.divide(diff**2,total[...,None],out=np.zeros_like(diff),where=total[...,None]>0)
        met=np.concatenate([total[...,None],part,abs(diff)],axis=3)
        np.testing.assert_allclose(met[:,:,:,1:4].sum(3),total)
        # all minus matched metric per taxon pair, observed and null.
        mean=met.mean((1,2));score=np.empty((PERM+1,g,7))
        score[0]=mean-(met*mask[...,None]).sum((1,2))/na[:,None]
        ix=np.arange(g)[None,:,None,None]
        for start in range(0,PERM,32):
            r=pp[start:start+32]
            q=met[ix,r[:,a,:,None],r[:,b,None,:]]
            score[start+1:start+1+len(r)]=mean[None,:,:]-(q*mask[None,...,None]).sum((2,3))/na[None,:,None]
        # Configuration: original independent empirical marginal contrast.
        cfgscore=np.stack([expected_distances(d.reshape(-1,3),rep==0 and k==0)-expected_distances(d[m],rep==0 and k==0)
                           for k,(d,m) in enumerate(zip(abs(diff),mask))])
        dx=(x[a,:,None,:]-x[b,None,:,:]).reshape(g,64,width)
        dy=diff.reshape(g,64,3)
        D=S[a]-S[b]
        # Full 4 signed specifications plus section fixed effects for pair means.
        specgrams={}
        for sample,ww in (("all_cells",np.ones((g,64))),("analogues",mask.reshape(g,64).astype(float))):
            ww=ww/ww.sum(1,keepdims=True)
            Q=np.concatenate([dx,dy],axis=2);m=(Q*ww[:,:,None]).sum(1)
            q=Q-m[:,None,:]
            specgrams[sample,"within_pair"]=np.einsum("nki,nkj,nk->nij",q,q,ww)
            specgrams[sample,"pair_mean"]=m[:,:,None]*m[:,None,:]
            F=np.column_stack([D,m])
            specgrams[sample,"pair_mean_section_FE"]=F[:,:,None]*F[:,None,:]
        for scope in keys:
            if scope.startswith("pair:"):
                sa,sb=scope[5:].split("|")
                f=(((lab[a]==sa)&(lab[b]==sb))|((lab[a]==sb)&(lab[b]==sa))).astype(float)
                wn=node[:,a]*node[:,b]*f[None,:]
            else:
                f=scopes[scope][a]*scopes[scope][b]
                N=refnode if scope=="all_reference" else node
                wn=N[:,a]*N[:,b]*f[None,:]
            ok=f>0
            supported=adequate(a,b,ok)
            if scope=="all_reference":supported=True
            if not supported:continue
            f=f/f.sum()
            pscore[scope,"cross"].append(np.einsum("rgt,g->rt",score,f))
            cfg[scope].append(np.einsum("gdt,g->dt",cfgscore,f))
            rr=np.unique(np.r_[a[ok],b[ok]]);cover[scope]["all"].update(cells[rr].ravel())
            e,u,v=np.nonzero(mask&ok[:,None,None]);cover[scope]["analogue"].update(cells[a[e],u]);cover[scope]["analogue"].update(cells[b[e],v])
            cover[scope]["groups"].append(int(ok.sum()));cover[scope]["near"].append(len(e))
            ssup[scope].append((len(rr),int(ok.sum()),len(set(lab[rr])-{"unmapped"})))
            for (sample,scale),G in specgrams.items():
                if scale.endswith("_FE") and (scope not in ("mapped","supported","section_weighted")):continue
                key=(scope,sample,scale)
                A=aggregate(G,wn)
                sacc.setdefault(key,[]).append(A)
                svalid.setdefault(key,[]).append(wn.sum(1)>0)
        # Within taxon original null: a common permutation across full cells,
        # applied to the same rarefactions rather than independent dyad shuffles.
        u,v=UV
        near=np.linalg.norm(x[:,u]-x[:,v],axis=2)<=threshold
        ok=(near.sum(1)>=2)&(near.sum(1)<len(u))
        dv=np.linalg.norm(y[:,u]-y[:,v],axis=2)
        scores=np.zeros((PERM+1,n))
        for t in np.flatnonzero(ok):
            p0=maps[t][:,picks[t]]
            d0=np.linalg.norm(taxa[t]["y"][p0[:,u]]-taxa[t]["y"][p0[:,v]],axis=2)
            scores[0,t]=dv[t].mean()-dv[t,near[t]].mean()
            scores[1:,t]=d0.mean(1)-d0[:,near[t]].mean(1)
        for s,f in scopes.items():
            z0=f*ok
            if (z0>0).sum()<(1 if s=="all_reference" else MIN_TAXA):continue
            pscore[s,"within"].append((scores@ (z0/z0.sum()))[:,None])
    # Emit all planned metric rows, even if no section support. No selection by p.
    for scope in keys:
        for lev in ("cross","within"):
            if lev=="within" and scope.startswith("pair:"):continue
            vs=pscore.get((scope,lev),[])
            names=METRICS if lev=="cross" else ("joint",)
            if len(vs)>=12:
                m=np.mean(vs,axis=0);null=m[1:].mean(0);ex=m[0]-null
                p=(1+(abs(m[1:]-null)>=abs(ex)-1e-12).sum(0))/(PERM+1)
            else:m=np.full((PERM+1,len(names)),np.nan);null=ex=p=np.full(len(names),np.nan)
            for j,metric in enumerate(names):
                family=("perm_cross_"+("joint" if j==0 else "part" if j<4 else "alone")) if lev=="cross" else "perm_within_joint"
                rows.append(dict(degrees=deg,variant=variant,module="permutation",level=lev,scope=scope,family=family,term=metric,endpoint="distance_reduction",taxa=np.nan,groups=np.nan,
                  estimate=ex[j],observed=m[0,j],null_mean=null[j],lo=np.nan,hi=np.nan,p=p[j],valid=len(vs),status="estimated" if len(vs)>=12 else "insufficient_support"))
        v=cfg.get(scope,[])
        for dim in (2,3):
            a=np.mean(v,axis=0)[dim-2] if len(v)>=12 else [np.nan,np.nan]
            configs.append(dict(degrees=deg,variant=variant,scope=scope,dimensions=dim,draws=len(v),observed=a[0],independent_marginals=a[1],excess=a[0]-a[1]))
        c=cover[scope]
        for sample in ("all","analogue"):
            q=z.loc[sorted(c[sample])]
            coverage.append(dict(degrees=deg,variant=variant,scope=scope,sample=sample,draws=len(c["groups"]),taxon_cells=len(q),geographic_cells=len(q.drop_duplicates(["_latcell","_loncell"])),
                observations=int(q.n_photos.sum()),mean_taxon_pairs=float(np.mean(c["groups"])) if c["groups"] else np.nan,mean_analogue_dyads=float(np.mean(c["near"])) if c["near"] else np.nan))
        for sample in ("all_cells","analogues"):
            for scale in ("within_pair","pair_mean","pair_mean_section_FE"):
                if scale.endswith("_FE") and scope not in ("mapped","supported","section_weighted"):continue
                key=(scope,sample,scale)
                ar=sacc.get(key,[]);ns=len(ar)
                if ns>=12:
                    A=np.mean(ar,axis=0);valid=np.all(svalid[key],axis=0)
                    # Signed section incidence differences are fixed-effect
                    # nuisance variables for pair means; use Schur complement
                    # with deterministic pseudoinverse on the observed span.
                    if scale.endswith("_FE"):
                        k=len(sections)
                        S0=A[:,:k,:k];B=A[:,:k,k:]
                        A=A[:,k:,k:]-B.transpose(0,2,1)@np.linalg.pinv(S0,rcond=1e-10)@B
                        A=(A+A.transpose(0,2,1))/2
                    vv=solve(A,width,3);vv[~valid]=np.nan
                else:vv=np.full((SIGNED_BOOT+1,width,3),np.nan)
                sup=ssup.get(scope,[])
                for j,axis in enumerate(AXES[:width]):
                    for t,trait in enumerate(TRAITS):
                        rr=interval(vv[:,j,t],SIGNED_BOOT)
                        signed.append(dict(degrees=deg,variant=variant,module="signed",level=sample+":"+scale,scope=scope,family="signed_all",term=axis,endpoint=trait,
                          taxa=min((q[0] for q in sup),default=0),groups=min((q[1] for q in sup),default=0),draws=ns,**rr,status="estimated" if np.isfinite(rr["lo"]) else "insufficient_support"))

def verify_original(perm,signed,config):
    # Exact original point/null replay for all published 3/5-axis endpoints.
    variants={"original3":("three_stages",""),"matched3":("native_seasonality","_matched3"),"seasonal5":("native_seasonality","_seasonal")}
    for var,(folder,suffix) in variants.items():
        r=pd.read_csv(ROOT/folder/("v5_signed_pairs"+suffix+".csv"))
        s=signed[(signed.variant==var)&(signed.scope=="all_reference")]
        for x in r.itertuples():
            q=s[(s.degrees==x.degrees)&(s.level==x.sample+":"+x.scale)&(s.term==x.axis)&(s.endpoint==x.trait)].iloc[0]
            np.testing.assert_allclose([q.estimate,q.lo,q.hi],[x.beta,x.lo,x.hi],atol=1e-8,rtol=1e-8)
        p=perm[(perm.variant==var)&(perm.scope=="all_reference")]
        r=pd.read_csv(ROOT/folder/("v5_within_analogue"+suffix+".csv"))
        for x in r.itertuples():
            q=p[(p.degrees==x.degrees)&(p.level=="within")&(p.term=="joint")].iloc[0]
            np.testing.assert_allclose([q.observed,q.null_mean,q.estimate,q.p],[x.observed,x.null_mean,x.excess,x.p],atol=1e-8,rtol=1e-8)
        if var=="original3":
            r=pd.read_csv(ROOT/folder/"v5_trait_convergence.csv")
            for x in r.itertuples():
                q=p[(p.degrees==x.degrees)&(p.level=="cross")&(p.term==x.metric)].iloc[0]
                np.testing.assert_allclose([q.observed,q.null_mean,q.estimate,q.p],[x.observed,x.null_mean,x.excess,x.p],atol=1e-8,rtol=1e-8)
            r=pd.read_csv(ROOT/folder/"v5_configuration_convergence.csv")
            for x in r.itertuples():
                q=config[(config.variant==var)&(config.scope=="all_reference")&(config.degrees==x.degrees)&(config.dimensions==x.dimensions)].iloc[0]
                np.testing.assert_allclose([q.observed,q.independent_marginals,q.excess],[x.observed,x.independent_marginals,x.excess],atol=1e-8,rtol=1e-8)
        else:
            r=pd.read_csv(ROOT/folder/("v5_cross_analogue"+suffix+".csv"))
            for x in r.itertuples():
                q=p[(p.degrees==x.degrees)&(p.level=="cross")&(p.term=="joint")].iloc[0]
                np.testing.assert_allclose([q.estimate,q.p],[x.excess,x.p],atol=1e-8,rtol=1e-8)
    print("PASS signed original 3/3matched/5, all original component/null and configuration point gates",flush=True)

def main():
    p=argparse.ArgumentParser()
    for k in ("source","receipt","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False)
    assert len(raw)==313350
    t=pd.read_csv(MAP);assert t.species.is_unique;mp=dict(zip(t.species,t.scheme+":"+t.section))
    d5,prov=load_source(a.source,a.receipt,EXTRA);d3,prov3=load_source(a.source,a.receipt)
    assert len(d5)==157822
    reg=[];ctx=[];diag=[];per=[];conf=[];coverage=[];signed=[];pca=[];audit=[]
    for variant,d,extra in (("original3",d3,()),("matched3",d5,EXTRA),("seasonal5",d5,EXTRA)):
        for deg in (1,5):
            cells,_=geo_aggregate(d,deg,extra);z,_=standardise_cells(cells,extra);z=z.reset_index(drop=True)
            taxa=h.eligible_taxa(z);keys=[];inds=[]
            for t,(k,g) in zip(taxa,z.groupby("accepted_key",sort=True),strict=True):
                assert t["taxon"]==str(k);keys.append(k);inds.append(g.index.to_numpy())
                if variant=="seasonal5":t["x"]=np.column_stack([t["x"],g[["_z6","_z7"]].to_numpy()])
                t["geo"]=g[["latitude","longitude"]].to_numpy()
            lab=resolve(raw,keys,mp);scopes,counts=design(lab)
            for s,f in scopes.items():
                ok=f>0
                audit.append(dict(degrees=deg,variant=variant,scope=s,taxa=int(ok.sum()),taxon_cells=sum(len(ix) for ix,k in zip(inds,ok) if k),sections=len(set(lab[ok])-{"unmapped"})))
            pca_stage(deg,variant,taxa,lab,scopes,pca)
            if variant=="seasonal5":
                assert (len(taxa),len(z))==({1:(63,7117),5:(31,814)}[deg])
                distance_stage(deg,taxa,lab,scopes,reg,ctx,diag)
            perm_rows(variant,deg,taxa,lab,scopes,inds,z,per,conf,coverage,signed)
    frames={"distance_all":pd.DataFrame(reg),"conditional_context":pd.DataFrame(ctx),"diagnostics":pd.DataFrame(diag),
        "permutation_all":pd.DataFrame(per),"configuration_all":pd.DataFrame(conf),"coverage_all":pd.DataFrame(coverage),
        "signed_all":pd.DataFrame(signed),"pca_all":pd.DataFrame(pca),"section_support":pd.DataFrame(audit)}
    verify_original(frames["permutation_all"],frames["signed_all"],frames["configuration_all"])
    a.out.mkdir(parents=True,exist_ok=True)
    for name,q in frames.items():
        if "family" in q:
            q["holm"]=np.nan
            # Every planned endpoint in each workflow/family and section scope.
            # Missing support counts as one; descriptive rows have no p.
            for _,r in q[q.family!="descriptive"].groupby(["variant","scope","family"],sort=False):
                p=r.p
                q.loc[r.index,"holm"]=np.where(p.notna(),multipletests(p.fillna(1),method="holm")[1],np.nan)
        assert not any(c in q for c in ("obs_id","taxon_name","accepted_key","latitude","longitude"))
        q.to_csv(a.out/(name+".csv"),index=False)
        print("OUTPUT",name,len(q),flush=True)
    # Audit all tests, not just the previously adopted positive ones.
    q=pd.concat([frames[k] for k in ("distance_all","permutation_all","signed_all")],ignore_index=True)
    sm=q.groupby(["module","variant","scope","family"],dropna=False).agg(planned=("status","size"),estimated=("p","count"),holm_supported=("holm",lambda x:int((x<.05).sum()))).reset_index()
    sm.to_csv(a.out/"complete_test_inventory.csv",index=False)
    core=q[q.scope.isin(["all_reference","mapped","supported","section_weighted"])]
    print("INVENTORY_BEGIN\n"+sm[sm.scope.isin(["all_reference","mapped","supported","section_weighted"])].to_csv(index=False)+"INVENTORY_END",flush=True)
    # Log all core 5-axis endpoint rows (including nulls) in the artifact; compact
    # console display for exact displayed estimands and the inventory above.
    log=core[(core.variant=="seasonal5")&(((core.module=="geographic_polynomial")&(core.term=="binary")&(core.endpoint=="joint"))|
       ((core.module=="distance")&(core.endpoint=="joint"))|
       ((core.module=="axis_context")&(core.term=="axis:precipitation_seasonality")&(core.endpoint=="joint"))|
       ((core.module=="signed")&(((core.term=="annual_rain")&(core.endpoint=="angle"))|((core.term=="precipitation_seasonality")&(core.endpoint=="chroma"))))|
       ((core.module=="permutation")&(core.term=="joint")))]
    print("CORE_DISPLAY_BEGIN\n"+log.to_csv(index=False,float_format="%.9g")+"CORE_DISPLAY_END",flush=True)
    (a.out/"receipt.json").write_text(json.dumps(dict(status="integrated_section_workflow_v1",source=prov,legacy3_source=prov3,
        map_rows=len(t),original_inputs_and_draws_replayed=True,draws=24,bootstrap_distance=BOOT,
        bootstrap_signed=SIGNED_BOOT,permutations=PERM,
        section_weighted="inverse number of mapped taxa in supported section (>=3), node weights before eligibility; pair weights product, not equal pair weights",
        section_FE="signed pair mean section-incidence contrasts projected out; within-pair or taxon-centered fixed section terms already absorbed",
        sections_and_pairs="all observed historical concepts and pairs entered; unsupported outputs missing",
        gates=">=10 group, >=8 taxa for new scopes; original full-reference gates retained for primary distance and original pair draws",
        original_reference="points for B/C; all published signed point/CI and permutation nulls, configuration point replay; new bootstrap families do not replace frozen inference",
        unknown_not_section=True,no_community_adjustment=True,no_PGLS=True,no_raw_export=True),indent=2)+"\n")
    print("PASS integrated Part I all outputs, all original replay gates",flush=True)

if __name__=="__main__":main()
