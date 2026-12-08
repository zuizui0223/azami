"""Four-climate-axis joint phenotype dependence, with five-axis sensitivity.

All probabilities are for observed photographic categories, not population
frequencies. The previous certified ridge solver and spherical basis are reused.
Dropping radiation means omitting its within, among and group-slope columns.
All fits share observations, categories, folds and penalty. No p-value search.
"""
import numpy as np
import pandas as pd
from scipy.special import softmax
from scipy import sparse
from scipy.spatial import cKDTree
from analysis.v5 import phenotype_probability_field as F

TRAITS=("angle","chroma","outline")
PAIRS=((0,1),(0,2),(1,2))
PAIR_NAMES=tuple(TRAITS[i]+"_x_"+TRAITS[j] for i,j in PAIRS)
CODES=np.indices((3,3,3)).reshape(3,-1).T
SCORE=CODES.astype(float)-1
HIGH=(CODES==2).astype(float)
M=F.marginal_matrix()
TAIL=M[:,[0,2,3,5,6,8]]
PROD=np.column_stack([SCORE[:,i]*SCORE[:,j] for i,j in PAIRS])
HPROD=np.column_stack([HIGH[:,i]*HIGH[:,j] for i,j in PAIRS])
# Conditional extreme log odds, averaged equally across the third trait's
# three levels. Invariant under arbitrary multiplicative single-trait factors.
OR=np.zeros((27,3))
for k,(i,j) in enumerate(PAIRS):
    OR[:,k]=np.where((CODES[:,i]!=1)&(CODES[:,j]!=1),np.where(CODES[:,i]==CODES[:,j],1.,-1.)/3.,0.)
NAMES=tuple(t+"_"+q for t in TRAITS for q in ("low","high"))+tuple("ordinal_cov_"+q for q in PAIR_NAMES)+tuple("high_high_excess_"+q for q in PAIR_NAMES)+tuple("conditional_logOR_"+q for q in PAIR_NAMES)
MODELS=("space_only","four_axis","five_axis")
EPS=1e-4

def row_prob(p):
    p=np.asarray(p,float)
    return p/p.sum(axis=1,keepdims=True)

def independence(p):
    m=F.marginal(row_prob(p))
    return (m[:,0,:,None,None]*m[:,1,None,:,None]*m[:,2,None,None,:]).reshape(-1,27)

def stats(p):
    p=row_prob(p)
    mu=p@SCORE;hi=p@HIGH
    cov=p@PROD-np.column_stack([mu[:,i]*mu[:,j] for i,j in PAIRS])
    excess=p@HPROD-np.column_stack([hi[:,i]*hi[:,j] for i,j in PAIRS])
    return np.column_stack([p@TAIL,cov,excess,np.log(np.maximum(p,1e-300))@OR])

def rake_chunk(source,target,iterations=150,tol=2e-7):
    """IPF keeps spatial-only log-linear association, replaces margins.
    Rowwise fit, same 3x3x3 categorical outcome; failures remain unavailable.
    """
    s=row_prob(source); t=F.marginal(row_prob(target))
    a=np.maximum(s.reshape(-1,3,3,3),1e-15)
    a/=a.sum((1,2,3),keepdims=True)
    for step in range(iterations):
        a*= (t[:,0]/np.maximum(a.sum((2,3)),1e-300))[:,:,None,None]
        a*= (t[:,1]/np.maximum(a.sum((1,3)),1e-300))[:,None,:,None]
        a*= (t[:,2]/np.maximum(a.sum((1,2)),1e-300))[:,None,None,:]
        if step%10==9:
            e=np.max(np.abs(F.marginal(a.reshape(-1,27))-t),axis=(1,2))
            if e.max()<=tol:break
    q=a.reshape(-1,27)
    e=np.max(np.abs(F.marginal(q)-t),axis=(1,2))
    return q,e<=tol,e

def rake(source,target):
    ans=[];ok=[];err=[]
    for j in range(0,len(source),4096):
        q,k,e=rake_chunk(source[j:j+4096],target[j:j+4096])
        ans.append(q);ok.append(k);err.append(e)
    return np.vstack(ans),np.concatenate(ok),np.concatenate(err)

# Two fixed spherical compact-support scales. These are covariance support
# lengths of the prior basis, NOT fitted ecological ranges or cells.
FINE_KNOTS=3072
FINE_SUPPORT_KM=900.
def fine_field(geo):
    p=F.unit(geo);v=F.knots(FINE_KNOTS)
    rad=2*np.sin(FINE_SUPPORT_KM/(2*F.EARTH))
    c=cKDTree(p).sparse_distance_matrix(cKDTree(v),rad,output_type="coo_matrix")
    u=np.clip(c.data/rad,0,1)
    z=sparse.csr_matrix(((1-u)**4*(1+4*u),(c.row,c.col)),shape=(len(p),len(v)))
    z.eliminate_zeros()
    scale=np.sqrt(np.asarray(z.multiply(z).sum(1)).ravel())
    if not np.all(scale>0):raise ValueError("fine spherical basis gap")
    return z.multiply((1/scale)[:,None]).tocsr()

def crossed_basis(z,g):
    co=z.tocoo();codes=g[co.row]*z.shape[1]+co.col
    _,iv=np.unique(codes,return_inverse=True)
    return sparse.csr_matrix((co.data,(co.row,iv)),shape=(len(g),int(iv.max())+1))

def hierarchy_design(geo,group,x,sections=None):
    """Historical section and taxon effects, crossed shared and taxon
    spatial fields at both fixed scales. Positive semi-definite covariance is
    induced by independent unit Gaussian priors on coefficients. MAP only.
    The section labels are aligned with sorted group levels. Unmapped taxa
    have no section intercept/slope and are never assigned a common section.
    """
    X0,X5,info=F.design(geo,group,x)
    g=info["group_codes"];n=len(g);ng=info["groups"];old=info["base"]
    z=fine_field(geo)
    ztax=crossed_basis(z,g)
    pieces=[X0,.8*z,.8*ztax]
    extra=[]
    if sections is not None:
        sections=np.asarray(sections,str);assert len(sections)==ng
        names=np.unique(sections[sections!="unmapped"])
        known=sections[g]!="unmapped"
        ids=np.searchsorted(names,sections[g][known])
        row=np.flatnonzero(known)
        if len(names):
            S=sparse.csr_matrix((np.ones(len(row)),(row,ids)),shape=(n,len(names)))
            # Known-mapping intercept is not an unknown-section random effect.
            pieces.extend([1.5*S,sparse.csr_matrix(known[:,None].astype(float))])
            w=X5[:,old:old+5].toarray()
            ix=(ids[:,None]*5+np.arange(5)).ravel()
            Z=sparse.csr_matrix((w[known].ravel(),(np.repeat(row,5),ix)),shape=(n,len(names)*5))
            extra.append(.35*Z)
        sc=np.full(n,-1,int);sc[known]=ids
    else:
        names=np.array([],dtype=str);known=np.zeros(n,bool);sc=np.full(n,-1,int)
    base=sparse.hstack(pieces,format="csr")
    full=sparse.hstack([base,X5[:,old:],*extra],format="csr")
    full.eliminate_zeros()
    info.update(base=base.shape[1],sections=len(names),known=known,section_codes=sc,
                section_slope_start=base.shape[1]+10+ng*5,
                fine_shared=z.shape[1],fine_taxon=ztax.shape[1])
    return base,full,info

def fit_models(geo,group,x,y,rad,with_derivatives=True,sections=None):
    x=np.asarray(x,float)
    assert x.shape[1]==5 and 0<=rad<5
    X0,X5,info=hierarchy_design(geo,group,x,sections)
    g=info["group_codes"];base=info["base"]
    keep=np.ones(X5.shape[1],bool)
    keep[base+rad]=False;keep[base+5+rad]=False
    keep[base+10+np.arange(info["groups"])*5+rad]=False
    if info["sections"]:
        keep[info["section_slope_start"]+np.arange(info["sections"])*5+rad]=False
    X4=X5[:,keep].tocsr()
    f=F.folds(geo);n=len(y)
    preds={k:np.empty((n,27),np.float32) for k in MODELS}
    deriv={k:np.full((n,2,5,len(NAMES)),np.nan,np.float32) for k in MODELS[1:]} if with_derivatives else {}
    diag=[]
    for k in range(F.NFOLD):
        train=f!=k;test=~train
        for name,X in zip(MODELS,(X0,X4,X5)):
            coef,d=F.fit(X[train],y[train])
            p=F.predict(X[test],coef);preds[name][test]=p
            d.update(fold=k,model=name,train_records=int(train.sum()),test_records=int(test.sum()),parameters=int(coef.size),
                sections=info["sections"],mapped_records=int(info["known"].sum()),fine_shared=info["fine_shared"],fine_taxon=info["fine_taxon"])
            diag.append(d)
            print("joint field",name,k,"gap",d.get("objective_gap_upper_per_record"),"certified",d["converged"],flush=True)
            if with_derivatives and name!="space_only":
                if name=="four_axis":
                    b=np.zeros((X5.shape[1],27));b[keep]=coef
                else:b=coef
                sc=info["section_codes"][test];mapped=sc>=0
                for i in range(5):
                    if name=="four_axis" and i==rad:continue
                    for lev in range(2):
                        if lev==0:
                            beta=b[base+i]+.35*b[base+10+g[test]*5+i]
                            if info["sections"]:
                                beta[mapped]+=.35*b[info["section_slope_start"]+sc[mapped]*5+i]
                        else:beta=b[base+5+i]
                        eta=np.log(np.maximum(p,1e-300))
                        deriv[name][test,lev,i]=(stats(softmax(eta+EPS*beta,axis=1))-stats(softmax(eta-EPS*beta,axis=1)))/(2*EPS)
    for p in preds.values():assert np.allclose(p.sum(1),1,atol=1e-6)
    return preds,deriv,f,diag

def wmean(v,w):
    return np.average(v,axis=0,weights=w)

def block_draw(values,w,blocks,seed=20261208,boot=999):
    v=np.asarray(values,float)
    if v.ndim==1:v=v[:,None]
    ids,g=np.unique(blocks,return_inverse=True)
    assert len(v)==len(w)==len(g)
    n=len(ids)
    den=np.bincount(g,weights=w,minlength=n)
    m=np.column_stack([np.bincount(g,weights=w*v[:,j],minlength=n) for j in range(v.shape[1])])
    rng=np.random.default_rng(seed)
    W=np.vstack([np.ones(n),rng.multinomial(n,np.full(n,1/n),size=boot)])
    return (W@m)/(W@den)[:,None]

def interval(a):
    a=np.asarray(a,float);v=a[1:][np.isfinite(a[1:])]
    if len(v)<.9*(len(a)-1):lo=hi=np.nan
    else:lo,hi=np.quantile(v,[.025,.975])
    return dict(estimate=float(a[0]),lo=float(lo),hi=float(hi),valid=len(v))

def weights(g):
    n=np.bincount(g)
    return {"record":np.ones(len(g)),"equal_group":1/n[g]}

def cov_partition(p,g,w):
    """Exact ordinal covariance identity on observed support.
    Within-site conditional covariance + within-group spatial mean covariance
    + among-group mean covariance = total predicted pooled covariance.
    """
    p=row_prob(p);w=w/w.sum()
    mu=p@SCORE
    a=wmean(stats(p)[:,6:9],w)
    mass=np.bincount(g,weights=w)
    gm=np.column_stack([np.bincount(g,weights=w*mu[:,i])/mass for i in range(3)])
    within=mu-gm[g];between=gm-wmean(gm,mass)
    b=np.array([wmean(within[:,i]*within[:,j],w) for i,j in PAIRS])
    c=np.array([wmean(between[:,i]*between[:,j],mass) for i,j in PAIRS])
    pooled=w@p; total=stats(pooled[None,:])[0,6:9]
    np.testing.assert_allclose(a+b+c,total,atol=2e-8)
    return np.stack([a,b,c,total])

def dependence_validation(preds,y):
    """Proper log-score comparisons on held-out photos.
    Independent and IPF nulls have exactly the tested field's margins.
    Positive = joint association improves prediction.
    """
    p0=preds["space_only"];out={}
    for name,p in preds.items():
        q=independence(p);ind=F.losses(q,y)-F.losses(p,y)
        out[name]=dict(joint_loss=F.losses(p,y),independent_minus_joint=ind)
        if name!="space_only":
            r,ok,err=rake(p0,p)
            d=F.losses(r,y)-F.losses(p,y);d[~ok]=np.nan
            out[name].update(space_association_minus_joint=d,rake_ok=ok,rake_error=err)
            print("IPF",name,"valid",int(ok.sum()),"of",len(ok),"max margin error",float(err.max()),flush=True)
    return out

def radiation_diagnostic(x,geo,g,rad):
    """Descriptive linear projection of the radiation axis on geographic
    position and 4 climate axes, within and among groups. No causal meaning.
    """
    x=np.asarray(x,float);g=np.asarray(g,int);v=F.unit(geo)
    z=np.column_stack([v,abs(v[:,2]),v**2,v[:,0]*v[:,1],v[:,0]*v[:,2],v[:,1]*v[:,2]])
    C=np.delete(x,rad,axis=1);A=np.column_stack([x[:,rad],z,C])
    n=np.bincount(g);w=1/n[g];w/=w.sum()
    mass=np.bincount(g,weights=w)
    gm=np.column_stack([np.bincount(g,weights=w*A[:,j])/mass for j in range(A.shape[1])])
    within=A-gm[g];between=gm
    def r2(A,w,idx):
        a=A-wmean(A,w);y=a[:,0];u=a[:,idx];sw=np.sqrt(w)
        b=np.linalg.lstsq(u*sw[:,None],y*sw,rcond=1e-9)[0]
        den=np.sum(w*y*y)
        return float(1-np.sum(w*(y-u@b)**2)/den) if den>1e-12 else np.nan
    rows=[]
    for level,a,ww in (("within_group",within,w),("among_groups",between,mass),("total",A,w)):
        if level=="among_groups" and len(mass)<15:continue
        j=list(range(1,1+z.shape[1]));k=list(range(1+z.shape[1],A.shape[1]))
        rg,rc,rb=r2(a,ww,j),r2(a,ww,k),r2(a,ww,j+k)
        rows.append(dict(level=level,geography_r2=rg,other_climate_r2=rc,joint_r2=rb,
            unique_geography=rb-rc,unique_climate=rb-rg,shared=rg+rc-rb))
    total=wmean((A[:,0]-wmean(A[:,0],w))**2,w)
    frac=wmean(within[:,0]**2,w)/total if total>0 else np.nan
    return rows,float(frac)

def section_partition(p,g,w,sections):
    """Mapped taxa only; within-site, within-taxon geographic, among taxa
    within section, and among-section ordinal covariance sum exactly.
    """
    lab=np.asarray(sections,str)
    use=lab[g]!="unmapped"
    if not use.any():return None
    p=row_prob(p[use]);w=w[use];w=w/w.sum()
    tg=np.unique(g[use],return_inverse=True)[1]
    sl=np.unique(lab[g[use]],return_inverse=True)[1]
    a=cov_partition(p,tg,w);b=cov_partition(p,sl,w)
    ans=np.stack([a[0],a[1],b[1]-a[1],b[2],a[3]])
    np.testing.assert_allclose(ans[:4].sum(0),ans[4],atol=2e-8)
    return ans

def section_clusters(g,sections):
    if sections is None:return np.zeros(len(g),int)
    lab=np.asarray(sections,str)
    # Unmapped taxa are separate clusters, not a fictitious section.
    cl=np.array([s if s!="unmapped" else "unmapped_taxon_"+str(i) for i,s in enumerate(lab)])
    return np.unique(cl,return_inverse=True)[1][g]

def joint_draw(values,w,blocks,cluster,seed=20261208,boot=999):
    """Pigeonhole resample geographic blocks and section/unknown-taxon
    clusters independently; conditional on trained fields. Not refit SEs.
    """
    v=np.asarray(values,float)
    if v.ndim==1:v=v[:,None]
    bg=np.unique(blocks,return_inverse=True)[1];sg=np.unique(cluster,return_inverse=True)[1]
    key=bg*(sg.max()+1)+sg
    ids,ix=np.unique(key,return_inverse=True)
    m=np.column_stack([np.bincount(ix,weights=w*v[:,j],minlength=len(ids)) for j in range(v.shape[1])])
    den=np.bincount(ix,weights=w,minlength=len(ids))
    rng=np.random.default_rng(seed);nb=bg.max()+1;ns=sg.max()+1
    wb=np.vstack([np.ones(nb),rng.multinomial(nb,np.full(nb,1/nb),size=boot)])
    ws=np.vstack([np.ones(ns),rng.multinomial(ns,np.full(ns,1/ns),size=boot)])
    a=wb[:,ids//ns]*ws[:,ids%ns]
    z=a@den
    return np.divide(a@m,z[:,None],out=np.full((len(z),m.shape[1]),np.nan),where=z[:,None]>0)

def residual_spatial(geo,g,y,preds,fold,seed=20261208):
    """Distance-stratified residual dot-product correlations on withheld
    observed category vectors, same taxon and same fold. Fixed sample
    of unique-coordinate anchors and nearest/random neighbours. Descriptive
    diagnostic, not an estimate of a latent covariance or a Moran test.
    """
    rng=np.random.default_rng(seed)
    xyz=F.unit(geo);edges=np.array([0.,20.,100.,500.,2000.,20020.])
    residual={k:np.eye(27,dtype=np.float32)[y]-p for k,p in preds.items()}
    rows=[]
    for name,r in residual.items():
        groups=[]
        for tax in np.unique(g):
            acc=np.zeros((5,4))
            for f in np.unique(fold[g==tax]):
                ids=np.flatnonzero((g==tax)&(fold==f))
                if len(ids)<2:continue
                # Same sampling across models, independent of phenotype.
                rr=np.random.default_rng(seed+int(tax)*101+int(f))
                anchors=ids[rr.choice(len(ids),min(len(ids),512),replace=False)]
                tree=cKDTree(xyz[ids])
                d,ix=tree.query(xyz[anchors],k=min(9,len(ids)))
                a=np.repeat(anchors,d.shape[1]);b=ids[ix.ravel()]
                # Also sample random within-fold pairs at broad distances.
                aa=np.repeat(anchors,8);bb=ids[rr.integers(len(ids),size=len(aa))]
                a=np.r_[a,aa];b=np.r_[b,bb]
                ok=a!=b;a=a[ok];b=b[ok]
                km=2*F.EARTH*np.arcsin(np.clip(np.linalg.norm(xyz[a]-xyz[b],axis=1)/2,0,1))
                # Exclude co-located photos: they do not establish a distance decay.
                keep=km>1e-6;a=a[keep];b=b[keep];km=km[keep]
                z=np.searchsorted(edges,km,side="right")-1
                for h in range(5):
                    sel=z==h
                    if not sel.any():continue
                    u=r[a[sel]];v=r[b[sel]]
                    acc[h]+=np.array([(u*v).sum(),(u*u).sum(),(v*v).sum(),len(u)])
            if acc[:,3].sum():groups.append(acc)
        if not groups:continue
        a=np.stack(groups)
        for h in range(5):
            x=a[:,h];ok=(x[:,1]*x[:,2]>1e-12)&(x[:,3]>0)
            if not ok.any():continue
            z=x[ok,0]/np.sqrt(x[ok,1]*x[ok,2])
            rows.append(dict(model=name,distance_lo_km=edges[h],distance_hi_km=edges[h+1],
                taxa=int(ok.sum()),pairs=int(x[ok,3].sum()),mean_group_residual_correlation=float(z.mean()),
                median_group_residual_correlation=float(np.median(z))))
    return rows

def self_test():
    rng=np.random.default_rng(3)
    p=rng.dirichlet(np.ones(27),size=20);q=independence(p)
    np.testing.assert_allclose(F.marginal(q),F.marginal(p),atol=1e-12)
    np.testing.assert_allclose(stats(q)[:,6:],0,atol=1e-12)
    r,ok,e=rake_chunk(p,p);assert ok.all()
    np.testing.assert_allclose(r,p,atol=1e-8)
    t=rng.dirichlet(np.ones(27),size=20);r,ok,e=rake_chunk(p,t)
    assert ok.all();np.testing.assert_allclose(F.marginal(r),F.marginal(t),atol=2e-7)
    # Multiplicative per-axis factors preserve all conditional 2x2 odds ratios.
    a=p.reshape(-1,3,3,3);b=r.reshape(-1,3,3,3)
    def odds(z):return z[:,0,0,0]*z[:,1,1,0]/(z[:,0,1,0]*z[:,1,0,0])
    np.testing.assert_allclose(odds(a),odds(b),rtol=1e-8)
    np.testing.assert_allclose(stats(p)[:,-3:],stats(r)[:,-3:],atol=1e-8)
    g=np.repeat(np.arange(4),5);cov_partition(p,g,np.ones(20))
    geo=rng.uniform([-60,-170],[60,170],(20,2));x=rng.normal(size=(20,5))
    a,b,info=F.design(geo,g,x);x[:,2]=0;c,d,ii=F.design(geo,g,x)
    keep=np.ones(b.shape[1],bool);j=info["base"];keep[j+2]=keep[j+7]=False;keep[j+10+np.arange(4)*5+2]=False
    np.testing.assert_allclose(b[:,keep].toarray(),d[:,keep].toarray())
    lab=np.array(["s1","s1","s2","unmapped"])
    a,b,info=hierarchy_design(geo,g,x,lab)
    assert info["sections"]==2 and info["known"].sum()==15
    assert np.all(info["section_codes"][g==3]==-1)
    # Unknown taxon's rows in the section-slope block must be identically zero.
    assert b[g==3,info["section_slope_start"]:].nnz==0
    np.testing.assert_allclose(np.asarray(fine_field(geo).power(2).sum(1)).ravel(),1.,atol=1e-10)
    print("PASS joint probability, IPF, covariance identity, section hierarchy and spherical field contracts")
if __name__=="__main__":self_test()
