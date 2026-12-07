"""Photo-level native Part I: no cell-level aggregation or degree grids.

Exploratory alternative to frozen 1/5-degree analysis. Source observations are
representative image measurements, not independent plants. All export is
aggregate only. Pairwise analyses use fixed weighted observation rarefactions.
"""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.special import ndtr
from analysis.v4.s1_climate_trait_hypervolume import load_source,PHENOTYPE,CLIMATE
from analysis.v4.s1_h3_climate_analogue_alignment import geographic_sector
from analysis.v5.part1_section_workflow import design,EXTRA,MAP,AXES
from analysis.v5.part1_section_integration import resolve,cov,matrices
from analysis.v5.part1_section_reanalysis import node_weights
from analysis.v5.part1_final_frozen import batch_cov
from analysis.v5.part1_all_community_sensitivity import interval
from analysis.v5.part1_bidirectional_distance import great_circle,groups_for,taxon_weights

BOOT=19999
RAREFY=8
DRAWS=48
PERM_DRAWS=24
PERM=499
CLIMATE_RMS=.9/np.sqrt(3)
GEO_TOL=np.log(1.25)
TRAITS=("angle","chroma","outline")
ENDPOINTS=("joint",)+TRAITS
SCOPES=("all_reference","mapped","supported","section_weighted")
WEIGHTS=("density100","photo_equal","density50","density200")
MIN_OBS=40
MIN_COORD=8
MIN_TAXA=8
MIN_PAIRS=10
GRID=np.arange(-30.,211.)
Q=np.arange(1,20)/20
TREND=(Q-Q.mean())/np.sum((Q-Q.mean())**2)
G=len(GRID)

def xyz(geo):
    a,b=np.radians(np.asarray(geo,float)).T
    return np.column_stack([np.cos(a)*np.cos(b),np.cos(a)*np.sin(b),np.sin(a)])

def local_weights(geo,radius):
    r=xyz(geo);n=cKDTree(r).query_ball_point(r,2*np.sin(radius/(2*6371.0088)),return_length=True)
    assert (n>=1).all()
    return 1/np.asarray(n,float)

def normalized(w):
    return w/w.sum()

def build(d,raw,mp):
    taxa=[];keys=[];excluded={"fewer_than_40_observations":0,"fewer_than_8_distinct_coordinates":0,"insufficient_neighbourhood_support":0}
    for k,g in d.groupby("accepted_key",sort=True):
        if len(g)<MIN_OBS:excluded["fewer_than_40_observations"]+=1;continue
        geo=g[["latitude","longitude"]].to_numpy(float)
        ncoord=len(np.unique(geo,axis=0))
        if ncoord<MIN_COORD:excluded["fewer_than_8_distinct_coordinates"]+=1;continue
        w=local_weights(geo,100)
        kish=w.sum()**2/(w@w)
        if w.sum()<2 or kish<8:excluded["insufficient_neighbourhood_support"]+=1;continue
        ww={"density100":normalized(w),"photo_equal":np.full(len(g),1/len(g)),
            "density50":normalized(local_weights(geo,50)),"density200":normalized(local_weights(geo,200))}
        Z=g[list(CLIMATE+EXTRA)+list(PHENOTYPE)].to_numpy(float)
        sector=int(np.bincount(geographic_sector(geo[:,1]),weights=ww["density100"],minlength=3).argmax())
        taxa.append(dict(Z=Z,geo=geo,weights=ww,sector=sector,ncoord=ncoord,mass=float(w.sum()),kish=float(kish)))
        keys.append(k)
    lab=resolve(raw,keys,mp)
    mean=np.mean([t["weights"]["density100"]@t["Z"] for t in taxa],axis=0)
    second=np.mean([t["weights"]["density100"]@(t["Z"]**2) for t in taxa],axis=0)
    sd=np.sqrt(second-mean**2)
    assert np.isfinite(sd).all() and (sd>0).all() and len(taxa)>=25
    for t in taxa:
        z=(t["Z"]-mean)/sd;t["x"]=z[:,:5];t["y"]=z[:,5:];t["spherical"]=xyz(t["geo"])
    assert sum(excluded.values())+len(taxa)==d.accepted_key.nunique()
    return taxa,lab,mean,sd,excluded

def coef(A,B):
    """Batched weighted least squares from sufficient moments."""
    sd=np.sqrt(np.maximum(np.diagonal(A,axis1=-2,axis2=-1),0))
    safe=np.where(sd>1e-12,sd,1)
    corr=A/safe[...,None,:]/safe[...,:,None]
    ev=np.linalg.eigvalsh(corr)
    ok=(sd>1e-12).all(-1)&(ev[...,0]>1e-9)&(ev[...,0]*1e9>ev[...,-1])
    out=np.full(B.shape,np.nan)
    if ok.any():out[ok]=np.linalg.solve(corr[ok],B[ok]/safe[ok,:,None])/safe[ok,:,None]
    return out

def agg(A,W):
    den=W.sum(1)
    return np.divide(W@A,den[:,None],out=np.zeros((len(W),A.shape[1])),where=den[:,None]>0)

def infer(v):
    return interval(np.asarray(v,float),BOOT)

def descriptive(v):
    r=np.asarray(v[1:]);r=r[np.isfinite(r)]
    lo,hi=np.quantile(r,[.025,.975]) if len(r)>=.9*BOOT and np.isfinite(v[0]) else (np.nan,np.nan)
    return dict(estimate=float(v[0]),lo=float(lo),hi=float(hi),valid=len(r))

def metadata(taxa,lab,f):
    ix=f>0;return dict(taxa=int(ix.sum()),observations=sum(len(t["y"]) for t,m in zip(taxa,ix) if m),sections=len(set(lab[ix])-{"unmapped"}))

def direct(taxa,lab,scopes,W0,W1):
    """All eligible observations; exact moments, no pair Monte Carlo."""
    arows=[];rrows=[];partition=[];pca=[]
    for weight in WEIGHTS:
        weights=[t["weights"][weight] for t in taxa]
        Z=[np.column_stack([t["x"],t["y"]]) for t in taxa]
        mu=np.stack([w@z for z,w in zip(Z,weights)])
        V=np.stack([cov(z,w) for z,w in zip(Z,weights)])
        # continuous geographic nuisance variables; no geographic grid.
        G=[]
        for t,w,z in zip(taxa,weights,Z):
            X=np.column_stack([z[:,:5],t["spherical"]])
            U=np.column_stack([X,z[:,5:]])
            G.append(cov(U,w))
        G=np.stack(G)
        for scope,f in (scopes.items() if weight=="density100" else [("all_reference",scopes["all_reference"])]):
            ix=f>0;meta=metadata(taxa,lab,f);W=(W0 if scope=="all_reference" else W1)*f[None,:]
            grouped=scope!="all_reference"
            if ix.sum()<MIN_TAXA:continue
            M=batch_cov(mu[ix],V[ix],lab[ix],W[:,ix],grouped)
            check=matrices(mu[ix],V[ix],lab[ix] if grouped else None,weights=f[ix])
            for level,mat in M.items():
                np.testing.assert_allclose(mat[0],check[level],atol=1e-10)
            total=np.trace(M["total"][:,5:,5:],axis1=1,axis2=2)
            ev,U=np.linalg.eigh(M["total"][0,5:,5:])
            for j in range(3):
                k=2-j;v=U[:,k];v*=np.sign(v[np.argmax(abs(v))])
                pca.append(dict(weight=weight,scope=scope,pc=j+1,fraction=ev[k]/ev.sum(),angle=v[0],chroma=v[1],outline=v[2],**meta))
            R={}
            for level,mat in M.items():
                C=mat[:,5:,5:];diag=np.diagonal(C,axis1=1,axis2=2)
                mets={"trace_share":np.trace(C,axis1=1,axis2=2)/total}
                for j,tr in enumerate(TRAITS):mets["variance_"+tr]=diag[:,j]
                for i,j in ((0,1),(0,2),(1,2)):
                    den=np.sqrt(np.maximum(diag[:,i]*diag[:,j],0))
                    mets["correlation_"+TRAITS[i]+"_"+TRAITS[j]]=np.divide(C[:,i,j],den,out=np.full(len(C),np.nan),where=den>1e-12)
                for m,v in mets.items():arows.append(dict(weight=weight,scope=scope,level=level,metric=m,**meta,**descriptive(v)))
                if level not in ("within_taxon","between_taxa","between_taxa_within_section"):continue
                if level!="within_taxon" and ix.sum()-5-(meta["sections"] if level.endswith("within_section") else 1)<10:continue
                b=coef(mat[:,:5,:5],mat[:,:5,5:]);R[level]=C-mat[:,5:,:5]@b
                for i,axis in enumerate(AXES):
                    for j,tr in enumerate(TRAITS):
                        rrows.append(dict(weight=weight,scope=scope,level=level,axis=axis,trait=tr,**meta,**infer(b[:,i,j])))
            if grouped and all(k in R for k in ("between_taxa","between_taxa_within_section")):
                trace=lambda a:np.trace(a,axis1=1,axis2=2)
                den=trace(M["between_taxa"][:,5:,5:])
                e=1-trace(R["between_taxa"])/den;s=1-trace(M["between_taxa_within_section"][:,5:,5:])/den
                j=1-trace(R["between_taxa_within_section"])/den
                terms={"unique_climate":j-s,"unique_section":j-e,"shared":e+s-j,"unexplained":1-j}
                np.testing.assert_allclose(sum(v[0] for v in terms.values()),1,atol=1e-9)
                for k,v in terms.items():partition.append(dict(weight=weight,scope=scope,term=k,**meta,**descriptive(v)))
            # Partial raw-photo climate slopes after linear spherical position.
            A=agg(G.reshape(len(G),-1),W).reshape(-1,11,11)
            b=coef(A[:,:8,:8],A[:,:8,8:])
            for i,axis in enumerate(AXES):
                for j,tr in enumerate(TRAITS):
                    rrows.append(dict(weight=weight,scope=scope,level="within_taxon_geographic_coordinates",axis=axis,trait=tr,**meta,**infer(b[:,i,j])))
    return arows,rrows,partition,pca

def centered_moment(X,Y):
    # X/Y shape group x sampled dyads x feature
    x=X-X.mean(1,keepdims=True);y=Y-Y.mean(1,keepdims=True)
    return np.concatenate([np.einsum("gni,gnj->gij",x,x).reshape(len(X),-1),
                           np.einsum("gni,gnj->gij",x,y).reshape(len(X),-1),
                           np.mean(y*y,axis=1)],axis=1)/1.0 / np.r_[np.full(x.shape[2]**2+x.shape[2]*y.shape[2],X.shape[1]),np.ones(y.shape[2])]

def regress(S,p,k=4,standardize=True):
    xx=S[:,:p*p].reshape(-1,p,p);xy=S[:,p*p:p*p+p*k].reshape(-1,p,k);yy=S[:,-k:]
    b=coef(xx,xy)
    if standardize:
        sx=np.sqrt(np.maximum(np.diagonal(xx,axis1=1,axis2=2),0))
        sy=np.sqrt(np.maximum(yy,0))
        b=np.divide(b*sx[:,:,None],sy[:,None,:],out=np.full_like(b,np.nan),where=sy[:,None,:]>1e-12)
    return b,xx,yy

def match_contrasts(c,g,y):
    """Two fixed geographic calipers; ties averaged. No phenotype selection."""
    n=len(c);res=np.zeros((n,2,4));ok=np.zeros((n,2),bool)
    for start in range(0,n,128):
        sl=slice(start,start+128);a=c[sl]<=CLIMATE_RMS
        gap=np.abs(g[sl,:,None]-g[sl,None,:])
        gap=np.where(a[:,:,None]&~a[:,None,:],gap,np.inf)
        best=gap.min(2);ties=np.isfinite(best[:,:,None])&np.isclose(gap,best[:,:,None],atol=1e-12,rtol=0)
        nt=ties.sum(2)
        ref=np.divide(np.einsum("gij,gjk->gik",ties,y[sl]),nt[:,:,None],
                      out=np.zeros_like(y[sl]),where=nt[:,:,None]>0)
        for j,tol in enumerate((GEO_TOL,np.log(1.10))):
            use=(best<=tol)&a;den=use.sum(1);ok[sl,j]=den>0
            res[sl,j]=np.divide(((y[sl]-ref)*use[:,:,None]).sum(1),den[:,None],
                out=np.zeros((len(a),4)),where=den[:,None]>0)
    return res,ok

def pair_design(x,y,geo,a,b,within):
    u,v=np.triu_indices(RAREFY,1) if within else np.indices((RAREFY,RAREFY)).reshape(2,-1)
    left=x[a[:,None],u];right=x[b[:,None],v];dx=np.abs(left-right);mid=(left+right)/2
    c=np.linalg.norm(dx,axis=2)/np.sqrt(5)
    g=np.log1p(great_circle(geo[a[:,None],u],geo[b[:,None],v])/100)
    f=np.abs(y[a[:,None],u]-y[b[:,None],v]);Y=np.concatenate([np.linalg.norm(f,axis=2,keepdims=True),f],axis=2)
    return {"B_binary":np.stack([c>CLIMATE_RMS,g,g*g],axis=2).astype(float),
            "B_continuous":np.stack([c,g,g*g],axis=2),
            "C_distance":np.stack([c,g],axis=2),
            "C_axis":np.concatenate([dx,g[:,:,None]],axis=2),
            "C_context":np.concatenate([np.stack([c,g],axis=2),mid,c[:,:,None]*mid,g[:,:,None]*mid],axis=2)},Y,c,g

def weights_pair(W,a,b,within):
    return W[:,a] if within else W[:,a]*W[:,b]

def support(a,b,ok):
    return ok.sum()>=MIN_PAIRS and np.unique(np.r_[a[ok],b[ok]]).size>=MIN_TAXA

def permutation_metrics(difference):
    d=np.linalg.norm(difference,axis=-1)
    part=np.divide(difference**2,d[...,None],out=np.zeros_like(difference),where=d[...,None]>0)
    np.testing.assert_allclose(part.sum(-1),d,atol=1e-10)
    return np.concatenate([d[...,None],part,np.abs(difference)],axis=-1)

def permutation_draw(x,y,a,b,within,factors,rng):
    # On fixed sampled *observations* with their original position, conditional
    # whole-vector shuffle within each taxon; never permute trait components.
    if within:
        u,v=np.triu_indices(RAREFY,1)
        c=np.linalg.norm(x[a[:,None],u]-x[b[:,None],v],axis=-1)/np.sqrt(5)
        mask=c<=CLIMATE_RMS;ok=(mask.sum(1)>=2)&(mask.sum(1)<len(u))
        a,b=a[ok],b[ok];mask=mask[ok]
        if not len(a):return {}
        f=permutation_metrics(y[a[:,None],u]-y[b[:,None],v])
        # pairwise metric matrix permits shared vector permutation.
    else:
        c=np.linalg.norm(x[a,:,None,:]-x[b,None,:,:],axis=-1)/np.sqrt(5)
        mask=c<=CLIMATE_RMS
        ok=(mask.sum((1,2))>=3)&(mask.any(1).sum(1)>=2)&(mask.any(2).sum(1)>=2)
        a,b=a[ok],b[ok];mask=mask[ok]
        if not len(a):return {}
    mat=permutation_metrics(y[a,:,None,:]-y[b,None,:,:])
    if within:mask=mask.reshape(len(a),-1);den=mask.sum(1)
    else:den=mask.sum((1,2))
    fs={}
    for s,fac in factors.items():
        w=fac[a] if within else fac[a]*fac[b]
        if support(a,b,w>0):fs[s]=w/w.sum()
    if not fs:return {}
    perms=np.argsort(rng.random((PERM,len(x),RAREFY)),axis=2)
    results={s:np.zeros((PERM+1,7)) for s in fs}
    idx=np.arange(len(a))[None,:,None,None]
    for start in [-1,*range(0,PERM,16)]:
        if start==-1:pp=np.broadcast_to(np.arange(RAREFY),(1,len(x),RAREFY));dest=slice(0,1)
        else:pp=perms[start:start+16];dest=slice(start+1,start+1+len(pp))
        # Compute one group batch at a time to bound memory.
        for j in range(0,len(a),128):
            sl=slice(j,j+128)
            m=mat[sl]
            q=m[np.arange(len(m))[None,:,None,None],pp[:,a[sl],:,None],pp[:,b[sl],None,:]]
            if within:
                q=q[:,:,u,v,:];s0=q.mean(2)-(q*mask[None,sl,:,None]).sum(2)/den[None,sl,None]
            else:
                s0=q.mean((2,3))-(q*mask[None,sl,:,:,None]).sum((2,3))/den[None,sl,None]
            for s,w in fs.items():results[s][dest]+=np.einsum("rgt,g->rt",s0,w[sl])
    for s,v in results.items():
        np.testing.assert_allclose(v[:,1:4].sum(1),v[:,0],atol=1e-9)
    return results

def pair_stage(taxa,lab,scopes,W0,W1,seed=202612101):
    """Raw photo rarefactions; distance moments, analogue null and signed pair slope."""
    n=len(taxa);sector=np.array([t["sector"] for t in taxa]);rng=np.random.default_rng(seed);prng=np.random.default_rng(seed+1)
    pairs={lev:groups_for(sector,lev=="within_taxon") for lev in ("within_taxon","cross_sector_taxon_pair")}
    sizes={"B_binary":3,"B_continuous":3,"C_distance":2,"C_axis":6,"C_context":17}
    moments={lev:{k:np.zeros((2,len(a),p*p+p*4+4)) for k,p in sizes.items()} for lev,(a,b) in pairs.items()}
    matches={lev:np.zeros((len(a),2,4)) for lev,(a,b) in pairs.items()}
    matchn={lev:np.zeros((len(a),2),int) for lev,(a,b) in pairs.items()}
    info={lev:np.zeros(len(a),int) for lev,(a,b) in pairs.items()}
    perm={};signed={s:np.zeros((BOOT+1,40)) for s in scopes}
    signed_support={s:[] for s in scopes};signed_valid={s:np.ones(BOOT+1,bool) for s in scopes}
    for draw in range(DRAWS):
        picks=[rng.choice(len(t["y"]),RAREFY,replace=False,p=t["weights"]["density100"]) for t in taxa]
        x,y,geo=(np.stack([t[k][p] for t,p in zip(taxa,picks)]) for k in ("x","y","geo"))
        for lev,(a,b) in pairs.items():
            within=lev=="within_taxon"
            designs,Y,c,g=pair_design(x,y,geo,a,b,within)
            info[lev]+=np.ptp(designs["B_binary"][:,:,0],axis=1)>0
            for k,X in designs.items():moments[lev][k][draw//(DRAWS//2)]+=centered_moment(X,Y)
            ac,ok=match_contrasts(c,g,Y);matches[lev]+=ac;matchn[lev]+=ok
            if draw<PERM_DRAWS:
                for s,res in permutation_draw(x,y,a,b,within,scopes,prng).items():
                    perm.setdefault((lev,s),[]).append(res)
            if not within:
                cm=c.reshape(len(a),RAREFY,RAREFY)<=CLIMATE_RMS
                eligible=(cm.sum((1,2))>=3)&(cm.any(1).sum(1)>=2)&(cm.any(2).sum(1)>=2)
                aa,bb=a[eligible],b[eligible]
                # For all Cartesian signed pairs the centered moments equal
                # the sum of the two taxon covariance matrices on that draw.
                z=np.concatenate([x,y],axis=2);z-=z.mean(1,keepdims=True)
                A=np.einsum("gni,gnj->gij",z[:,:,:5],z[:,:,:5])/RAREFY
                B=np.einsum("gni,gnj->gij",z[:,:,:5],z[:,:,5:])/RAREFY
                T=np.column_stack([A.reshape(n,25),B.reshape(n,15)])
                for s,f in scopes.items():
                    fpair=f[aa]*f[bb];ok=fpair>0
                    if not support(aa,bb,ok):continue
                    signed_support[s].append((int(np.unique(np.r_[aa[ok],bb[ok]]).size),int(ok.sum())))
                    W=W0 if s=="all_reference" else W1
                    incidence=np.zeros((len(aa),n))
                    incidence[np.arange(len(aa)),aa]+=1
                    incidence[np.arange(len(aa)),bb]+=1
                    for start in range(0,BOOT+1,512):
                        end=min(start+512,BOOT+1)
                        w=W[start:end,aa]*W[start:end,bb]*fpair[None,:]
                        signed_valid[s][start:end]&=w.sum(1)>0
                        signed[s][start:end]+=agg(T,w@incidence)
        if (draw+1)%8==0:print("PASS raw photo pair draws",draw+1,flush=True)
    rows=[];permrows=[];r2=[]
    for lev,(a,b) in pairs.items():
        within=lev=="within_taxon"
        for s,f in scopes.items():
            W=weights_pair((W0 if s=="all_reference" else W1)*f[None,:],a,b,within)
            ok=W[0]>0
            if not support(a,b,ok):continue
            meta=dict(level=lev,scope=s,taxa=int(np.unique(np.r_[a[ok],b[ok]]).size),groups=int(ok.sum()),draws=DRAWS)
            for k,p in sizes.items():
                if k=="B_binary" and not support(a,b,ok&(info[lev]>0)):continue
                S=moments[lev][k].sum(0)/DRAWS
                b0,A,yy=regress(agg(S,W),p,standardize=k not in ("B_binary","B_continuous","C_context"))
                if k=="C_context":
                    sx=np.sqrt(np.maximum(A[:,0,0],0));sy=np.sqrt(np.maximum(yy,0))
                    b0=np.divide(b0[:,7:12,:]*sx[:,None,None],sy[:,None,:],out=np.full_like(b0[:,7:12,:],np.nan),where=sy[:,None,:]>0)
                    terms=AXES
                elif k=="C_axis":b0=b0[:,:5,:];terms=AXES
                elif k=="C_distance":terms=("climate_distance","geographic_distance")
                else:b0=b0[:,:1,:];terms=("nonanalogue" if k=="B_binary" else "climate_distance",)
                halves=[]
                for l in range(2):
                    v,A0,yy0=regress(agg(moments[lev][k][l]/(DRAWS//2),W[:1]),p,standardize=k not in ("B_binary","B_continuous","C_context"))
                    if k=="C_context":v=v[:,7:12,:]*np.sqrt(A0[:,0,0])[:,None,None]/np.sqrt(yy0)[:,None,:]
                    halves.append(v[0])
                for i,term in enumerate(terms):
                    for j,tr in enumerate(ENDPOINTS):
                        rows.append(dict(**meta,model=k,term=term,trait=tr,half1=float(halves[0][i,j]),half2=float(halves[1][i,j]),**infer(b0[:,i,j])))
            for j,term in enumerate(("geographic_match","geographic_match_tight")):
                m=ok&(matchn[lev][:,j]>=DRAWS//2)
                if not support(a,b,m):continue
                Z=np.divide(matches[lev][:,j],matchn[lev][:,j,None],out=np.zeros_like(matches[lev][:,j]),where=matchn[lev][:,j,None]>0)
                WW=W*m[None,:];v=agg(Z,WW);v[WW.sum(1)==0]=np.nan
                for k,tr in enumerate(ENDPOINTS):
                    rows.append(dict(**{**meta,"taxa":int(np.unique(np.r_[a[m],b[m]]).size),"groups":int(m.sum())},model="C_match",term=term,trait=tr,half1=np.nan,half2=np.nan,**infer(v[:,k])))
            vals=perm.get((lev,s),[])
            if len(vals)>=12:
                V=np.mean(vals,axis=0);null=V[1:].mean(0);ex=V[0]-null
                pp=(1+np.sum(abs(V[1:]-null)>=abs(ex)-1e-12,axis=0))/(PERM+1)
                for i,k in enumerate(("joint","angle_part","chroma_part","outline_part","angle_alone","chroma_alone","outline_alone")):
                    permrows.append(dict(level=lev,scope=s,metric=k,draws=len(vals),observed=V[0,i],null_mean=null[i],excess=ex[i],p=pp[i]))
    for s,v in signed.items():
        nd=len(signed_support[s])
        if nd<24:continue
        Z=v/nd;b=coef(Z[:,:25].reshape(-1,5,5),Z[:,25:].reshape(-1,5,3));b[~signed_valid[s]]=np.nan
        for i,ax in enumerate(AXES):
            for j,tr in enumerate(TRAITS):
                r2.append(dict(weight="density100",scope=s,level="cross_sector_analogue_qualified_pairs",axis=ax,trait=tr,
                    taxa=min(v[0] for v in signed_support[s]),observations=np.nan,sections=np.nan,
                    minimum_pairs=min(v[1] for v in signed_support[s]),draws=nd,**infer(b[:,i,j])))
    return rows,permrows,r2

def cdf_moments(t,weight,geography):
    """Exact photo-level kernel CDF linear projection; common degree scale."""
    w=t["weights"][weight];x=t["x"]
    if geography:x=np.column_stack([x,t["spherical"]])
    x=x-w@x;y=t["Z"][:,5]
    p=x.shape[1];A=x.T@(x*w[:,None]);B=np.zeros((p,2*G+1));mu=np.zeros(2*G+1)
    for start in range(0,len(y),2048):
        sl=slice(start,start+2048);z=(GRID[None,:]-y[sl,None])/5
        Y=np.column_stack([ndtr(z),np.exp(-.5*z*z)/(5*np.sqrt(2*np.pi)),y[sl]])
        B+=x[sl].T@(Y*w[sl,None]);mu+=w[sl]@Y
    return np.r_[A.ravel(),B.ravel(),mu]

def qder(F,D,B):
    n=len(F);val=np.full((n,19),np.nan);base=val.copy()
    rr=np.arange(n)
    for j,q in enumerate(Q):
        i=np.sum(F<q,axis=1)-1;ok=(i>=0)&(i<G-1);i=np.clip(i,0,G-2)
        gap=F[rr,i+1]-F[rr,i]
        k=np.divide(q-F[rr,i],gap,out=np.zeros(n),where=gap>1e-12)
        density=D[rr,i]+k*(D[rr,i+1]-D[rr,i]);b=B[rr,i]+k*(B[rr,i+1]-B[rr,i])
        ok&=(gap>1e-12)&(density>=1e-4)&np.isfinite(b)
        val[ok,j]=-b[ok]/density[ok];base[ok,j]=GRID[i[ok]]+k[ok]
    return val,base

def distribution(taxa,lab,scopes,W0,W1):
    rows=[];curves=[]
    for weight in WEIGHTS:
        for geo in ((False,True) if weight=="density100" else (False,)):
            p=8 if geo else 5;K=2*G+1
            M=np.stack([cdf_moments(t,weight,geo) for t in taxa])
            for s,f in (scopes.items() if weight=="density100" else [("all_reference",scopes["all_reference"])]):
                meta=metadata(taxa,lab,f)
                if meta["taxa"]<MIN_TAXA:continue
                W=(W0 if s=="all_reference" else W1)*f[None,:];vs=[];cs=[];bases=[]
                for start in range(0,BOOT+1,256):
                    Z=agg(M,W[start:start+256]);A=Z[:,:p*p].reshape(-1,p,p);B=Z[:,p*p:p*p+p*K].reshape(-1,p,K);F=Z[:,-K:]
                    v=coef(A,B)[:,0];q,base=qder(F[:,:G],F[:,G:2*G],v[:,:G])
                    np.testing.assert_allclose(-np.sum((v[:,1:G]+v[:,:G-1])*.5,axis=1),v[:,-1],atol=1e-6,equal_nan=True)
                    vs.append(np.column_stack([q,q@TREND,q[:,17]-q[:,1],q[:,17]-q[:,9],v[:,-1]]));cs.append(-100*v[:,:G]);bases.append(base)
                V=np.concatenate(vs);C=np.concatenate(cs);base=np.concatenate(bases)
                mode="within_taxon_geographic_coordinates" if geo else "within_taxon"
                metrics=[f"q{int(round(q*100)):02d}" for q in Q]+["rank_gradient","q90_minus_q10","q90_minus_q50","mean"]
                good=np.isfinite(V[1:,:19]).all(1);band=np.full(19,np.nan)
                if good.sum()>=.9*BOOT and np.isfinite(V[0,:19]).all():
                    r=V[1:,:19][good];sd=r.std(0,ddof=1)
                    if (sd>1e-12).all():band=np.quantile(np.max(abs(r-V[0,:19])/sd,axis=1),.95)*sd
                for i,m in enumerate(metrics):
                    rows.append(dict(weight=weight,scope=s,level=mode,metric=m,**meta,
                       baseline_angle=base[0,i] if i<19 else np.nan,simultaneous_lo=V[0,i]-band[i] if i<19 else np.nan,
                       simultaneous_hi=V[0,i]+band[i] if i<19 else np.nan,**infer(V[:,i])))
                for i,ang in enumerate(GRID):
                    if 0<=ang<=180:curves.append(dict(weight=weight,scope=s,level=mode,angle_deg=ang,**meta,**infer(C[:,i])))
    return rows,curves

def main():
    p=argparse.ArgumentParser()
    for k in ("source","receipt","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();d,prov=load_source(a.source,a.receipt,EXTRA);assert len(d)==157822 and d.accepted_key.nunique()==242
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False);assert len(raw)==313350
    t=pd.read_csv(MAP);assert len(t)==174 and t.species.is_unique
    mp=dict(zip(t.species,t.scheme+":"+t.section))
    taxa,lab,mean,sd,excluded=build(d,raw,mp);n=len(taxa)
    scopes,_=design(lab);scopes={s:scopes[s] for s in SCOPES}
    W0=np.vstack([np.ones(n,int),np.random.default_rng(202612101).multinomial(n,np.full(n,1/n),size=BOOT)])
    W1=node_weights(lab,BOOT,202612102)
    coverage=[dict(scope=s,**metadata(taxa,lab,f)) for s,f in scopes.items()]
    print("COVERAGE_BEGIN\n"+pd.DataFrame(coverage).to_csv(index=False)+"COVERAGE_END",flush=True)
    A,R,P,PCA=direct(taxa,lab,scopes,W0,W1)
    print("PASS all-photo covariance and signed slopes",flush=True)
    D,N,Rpair=pair_stage(taxa,lab,scopes,W0,W1)
    print("PASS raw pair moments, geographic matching, conditional nulls",flush=True)
    O,S=distribution(taxa,lab,scopes,W0,W1)
    print("PASS observation-level continuous orientation distribution",flush=True)
    a.out.mkdir(parents=True,exist_ok=True)
    frames={"covariance":pd.DataFrame(A),"signed":pd.DataFrame(R+Rpair),"variance_partition":pd.DataFrame(P),"pca":pd.DataFrame(PCA),
            "distance":pd.DataFrame(D),"permutation":pd.DataFrame(N),"orientation_quantiles":pd.DataFrame(O),"orientation_survival":pd.DataFrame(S),"coverage":pd.DataFrame(coverage)}
    for k,q in frames.items():
        assert not any(c in q for c in ("accepted_key","taxon_name","obs_id","latitude","longitude"))
        q.to_csv(a.out/(k+".csv"),index=False)
        print("OUTPUT",k,len(q),flush=True)
        if k=="covariance":q=q[q.metric=="trace_share"]
        elif k=="distance":q=q[q.trait=="joint"]
        elif k=="signed":q=q[(q.axis=="annual_rain")&(q.trait=="angle")|(q.axis=="precipitation_seasonality")&(q.trait=="chroma")]
        elif k=="orientation_survival":q=q[q.angle_deg.mod(15)==0]
        elif k=="orientation_quantiles":q=q[q.metric.isin(["q05","q10","q25","q50","q75","q90","q95","rank_gradient","q90_minus_q10","mean"])]
        elif k in ("pca","variance_partition","coverage"):continue
        print(k.upper()+"_BEGIN\n"+q.to_csv(index=False,float_format="%.10g")+k.upper()+"_END",flush=True)
    receipt=dict(status="exploratory_raw_observation_part1",source=prov,excluded_taxa=excluded,eligible_taxa=n,
        global_mean=dict(zip(AXES+TRAITS,mean)),global_sd=dict(zip(AXES+TRAITS,sd)),
        coverage=coverage,map_sha256=hashlib.sha256(MAP.read_bytes()).hexdigest(),bootstrap=BOOT,
        no_cell_aggregation=True,weighting="equal taxon total weight, inverse same-taxon spherical neighbourhood count 100 km; fixed 50/200km and equal-photo sensitivities for exact moments",
        support=">=40 photos, >=8 distinct coordinate pairs, Kish>=8 and inverse-neighbour mass>=2",
        raw_pair_design="48 x 8 distinct PPS-without-replacement photos per taxon; both half-draw point estimates; primary 100 km weights; all distinct within-taxon sample pairs and all 64 cross-sector photo pairs",
        binary_threshold="original RMS .9/sqrt(3) on new fixed pooled raw observation scales",permutation_draws=PERM_DRAWS,permutations=PERM,
        signed_pair="climate-only analogue-qualified cross-sector pairs, all signed photo combinations centered per pair",
        orientation="Gaussian 5-degree smooth CDF, inverse derivative at marginal reference quantile; not conditional quantile regression",
        inference="conditional shared taxon-node bootstrap; pointwise CI, centered-tail approximate P; no new Holm or selection; continuous spherical coordinates sensitivity not full spatial autocorrelation correction",
        no_new_community=True,no_PGLS=True,no_main_or_poster_change=True,no_raw_exports=True)
    (a.out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("RECEIPT_BEGIN\n"+json.dumps(receipt)+"\nRECEIPT_END",flush=True)
    print("PASS raw Part I complete core workflows",flush=True)
if __name__=="__main__":main()
