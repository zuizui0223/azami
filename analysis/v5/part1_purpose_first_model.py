"""Purpose-first Part I: observed-distance associations on full candidate roster.

R1: joint + marginal observed distances, continuous climate/geography,
all taxon groups; overlap target for hierarchy comparison.
R2: signed within-taxon location contrasts with continuous distance interaction.
No old cross-sector gate, arbitrary ecological scale or result-driven selection.
"""
import argparse, gc, json
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import qmc, t as student_t, norm
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve_triangular
from statsmodels.stats.multitest import multipletests
from analysis.v5 import part1_purpose_first_support as A
from analysis.v5 import part1_common_scale_bridge as B
from analysis.v5 import part1_grid_free_all_eligible as G
from analysis.v5 import part1_grid_free_hierarchical_vecchia as H
from analysis.v5 import part1_grid_free_hierarchical_multiscale as M
from analysis.v5 import part1_grid_free_sections as S
from analysis.v5 import part1_v169_observation_shared_geography as V
from analysis.v5.part1_section_integration import resolve
from analysis.v5.part1_all_eligible import trait_cohorts
from analysis.v4.s1_climate_trait_hypervolume import load_source

SEED=20261209
GEOSCALE=np.log1p(1000.)
# Fixed from the successful outcome-blind joint location-support audit.
R2_REF=4.169147705/GEOSCALE
NUM_TOL=.05
BAL_TOL=.10
ENDS=("joint","angle","chroma","outline")
LEVELS=("within","among")
LOCK=Path("analysis/v5/V18_PART1_RESULTS_AND_R2_LOCK_20261209.md")

def bank(dim,power,offset):
    return qmc.Sobol(dim,scramble=True,seed=SEED+offset).random_base2(power)

def build(z,geo,label):
    xy=geo.copy()
    xy[xy[:,1]==180,1]=-180
    xy[np.abs(xy[:,0])==90,1]=0
    loc,inv,count=np.unique(xy,axis=0,return_inverse=True,return_counts=True)
    def avg(x):
        return np.column_stack([np.bincount(inv,weights=x[:,k])/count for k in range(x.shape[1])])
    x=avg(z[:,:5]);y=avg(z[:,5:])
    assert np.max(abs(z[:,:5]-x[inv]))<1e-8
    order=np.argsort(inv,kind="stable")
    start=np.r_[0,np.cumsum(count)[:-1]]
    return dict(x=x,y=y,geo=B.xyz(loc),n=len(loc),nobs=len(z),inv=inv,count=count,start=start,
                sorted_y=z[order,5:],sorted_inv=inv[order],label=label)

def groups_for(gs,level):
    for i,a in enumerate(gs):
        if level=="within":
            if a["n"]>=2:yield i,i
        else:
            for j in range(i+1,len(gs)):yield i,j

def draw_records(a,b,same,u):
    # Exact for small record groups, including unequal repeated-coordinate counts.
    total=a["nobs"]*(a["nobs"]-1)//2 if same else a["nobs"]*b["nobs"]
    if total<=256:
        if same:
            p,q=np.triu_indices(a["nobs"],1)
            keep=a["sorted_inv"][p]!=a["sorted_inv"][q]
            p,q=p[keep],q[keep]
        else:
            p=np.repeat(np.arange(a["nobs"]),b["nobs"]);q=np.tile(np.arange(b["nobs"]),a["nobs"])
        i,j=a["sorted_inv"][p],b["sorted_inv"][q]
        w=1./(a["count"][i]*b["count"][j])
        w=w/w.sum()
    else:
        if same:i,j=A.within_indices(a["n"],u[:,:2])
        else:
            i=np.minimum((u[:,0]*a["n"]).astype(int),a["n"]-1)
            j=np.minimum((u[:,1]*b["n"]).astype(int),b["n"]-1)
        p=a["start"][i]+np.minimum((u[:,2]*a["count"][i]).astype(int),a["count"][i]-1)
        q=b["start"][j]+np.minimum((u[:,3]*b["count"][j]).astype(int),b["count"][j]-1)
        w=np.full(len(i),1./len(i))
    if same:assert (i!=j).all()
    return i,j,p,q,w

def geo_climate(a,b,i,j):
    dg,dc=A.pair_dist(a,b,i,j)
    return dc,np.log1p(dg)/GEOSCALE

def features(c,g):
    return np.column_stack([c,g,c*c,g*g,c*g])

def train_overlap(gs,inds):
    # Separate outcome-blind training quadrature; equal level and group mass.
    u=bank(4,8,10)
    F=[];W=[];Y=[]
    for lev in LEVELS:
        n=len(inds[lev])
        for i,j in inds[lev]:
            a,b=gs[i],gs[j]
            ii,jj,_,_,w=draw_records(a,b,i==j,u)
            c,g=geo_climate(a,b,ii,jj)
            F.append(features(c,g));W.append(w/(2*n))
            Y.append(np.full(len(w),lev=="among",dtype=float))
    f=np.concatenate(F);w=np.concatenate(W);y=np.concatenate(Y)
    del F,W,Y
    mu=w@f
    sd=np.sqrt(w@((f-mu)**2))
    assert (sd>0).all()
    x=np.column_stack([np.ones(len(f)),(f-mu)/sd]);del f
    def obj(beta):
        eta=x@beta
        val=float(w@(np.logaddexp(0,eta)-y*eta)+.5e-8*(beta[1:]@beta[1:]))
        gr=x.T@(w*(expit(eta)-y));gr[1:]+=1e-8*beta[1:]
        return val,gr
    opt=minimize(obj,np.zeros(x.shape[1]),jac=True,method="L-BFGS-B",
        options=dict(maxiter=200,ftol=1e-12,gtol=1e-8))
    assert opt.success and np.isfinite(opt.x).all()
    return dict(mu=mu,sd=sd,beta=opt.x,loss=float(opt.fun),iterations=int(opt.nit),
                training_gradient=float(np.max(abs(obj(opt.x)[1]))))

def overlap_weight(model,f,level):
    eta=model["beta"][0]+((f-model["mu"])/model["sd"])@model["beta"][1:]
    return expit(eta if level=="within" else -eta)

def block_labels(lab):
    return np.array([("known:"+str(s)) if s!="unmapped" else ("unmapped:"+str(i)) for i,s in enumerate(lab)])

def matrix_fit(xx,xy):
    d=np.sqrt(np.diag(xx))
    if (d<=0).any():return np.full(xy.shape,np.nan),np.inf
    corr=xx/d[:,None]/d[None,:];cond=float(np.linalg.cond(corr))
    if not np.isfinite(cond) or cond>1e9:return np.full(xy.shape,np.nan),cond
    return np.linalg.solve(corr,xy/d[:,None])/d[:,None],cond

def jack_interval(value,loo):
    n=len(loo)
    if n<3 or not np.isfinite(loo).all() or not np.isfinite(value):return (np.nan,)*4
    se=float(np.sqrt((n-1)/n*np.sum((loo-loo.mean())**2)))
    if se<=0:return (np.nan,)*4
    q=student_t.ppf(.975,n-1)
    return se,value-q*se,value+q*se,float(2*student_t.sf(abs(value/se),n-1))

def r1_accumulate(gs,inds,bl,model,offset):
    out={}
    for lev in LEVELS:
        u=bank(4,12 if lev=="within" else 10,offset)
        for scope in ("full","overlap"):
            out[lev,scope]=dict(xx=np.zeros((4,4)),xy=np.zeros((4,4)),
                removed=defaultdict(lambda:[np.zeros((4,4)),np.zeros((4,4))]),
                sumw=0.,sumw2=0.,f=np.zeros(5),f2=np.zeros(5),groups=0)
        for i,j in inds[lev]:
            a,b=gs[i],gs[j]
            ii,jj,p,q,w=draw_records(a,b,i==j,u)
            c,g=geo_climate(a,b,ii,jj)
            f=features(c,g)
            X=np.column_stack([np.ones(len(c)),c,g,c*g])
            yy=abs(a["sorted_y"][p]-b["sorted_y"][q])
            Y=np.column_stack([np.linalg.norm(yy,axis=1),yy])
            for scope in ("full","overlap"):
                v=w if scope=="full" else w*overlap_weight(model,f,lev)
                m=out[lev,scope];vx=v[:,None]*X
                xx=X.T@vx;xy=vx.T@Y
                m["xx"]+=xx;m["xy"]+=xy
                mass=float(v.sum());m["sumw"]+=mass;m["sumw2"]+=mass**2
                m["f"]+=v@f;m["f2"]+=v@(f*f);m["groups"]+=1
                for k in {bl[i],bl[j]}:
                    m["removed"][k][0]+=xx;m["removed"][k][1]+=xy
    return out

def combine(a,b):
    o={}
    for k in a:
        x,y=a[k],b[k]
        o[k]={name:(x[name]+y[name])/2 for name in ("xx","xy","sumw","sumw2","f","f2","groups")}
        o[k]["removed"]={g:[(x["removed"][g][i]+y["removed"][g][i])/2 for i in range(2)]
                         for g in x["removed"].keys()|y["removed"].keys()}
    return o

def r1(gs,bl):
    inds={lev:list(groups_for(gs,lev)) for lev in LEVELS}
    assert len(inds["among"])==29161 and len(inds["within"])==206
    model=train_overlap(gs,inds)
    banks=[r1_accumulate(gs,inds,bl,model,off) for off in (21,22)]
    combined=combine(*banks)
    a,b=[combined[lev,"overlap"] for lev in LEVELS]
    means=[m["f"]/m["sumw"] for m in (a,b)]
    vv=[m["f2"]/m["sumw"]-q*q for m,q in zip((a,b),means)]
    ref=float((means[0][1]+means[1][1])/2)
    smd=(means[0]-means[1])/np.sqrt(np.maximum((vv[0]+vv[1])/2,1e-14))
    balance=pd.DataFrame(dict(feature=("climate_rms","log_distance","climate_squared","log_distance_squared","interaction"),
        within=means[0],among=means[1],standardized_difference=smd))
    gate=bool(np.max(abs(smd))<=BAL_TOL)
    # Same reference distance for all fits; descriptive full-support slopes
    # and overlap-weighted contrasts target different distributions.
    C=np.array([[0.,1.,0.,ref],[0.,0.,0.,1.]])
    blockset=sorted(set(bl));res=[];diags=[]
    for scope in ("full","overlap"):
        est={};jks={};be={}
        for lev in LEVELS:
            m=combined[lev,scope];beta,cond=matrix_fit(m["xx"],m["xy"])
            est[lev]=C@beta
            be[lev]=[C@matrix_fit(z[lev,scope]["xx"],z[lev,scope]["xy"])[0] for z in banks]
            jks[lev]=np.stack([C@matrix_fit(m["xx"]-m["removed"].get(k,[0,0])[0],m["xy"]-m["removed"].get(k,[0,0])[1])[0] for k in blockset])
            diags.append(dict(scope=scope,level=lev,groups=int(m["groups"]),
                group_mass_retained=float(m["sumw"]/m["groups"]),effective_groups=float(m["sumw"]**2/m["sumw2"]),
                fixed_design_condition=cond,reference_distance_km=float(np.expm1(ref*GEOSCALE)),
                max_overlap_smd=float(np.max(abs(smd))),overlap_balance_pass=gate,
                blocks=len(blockset),training_loss=model["loss"],training_iterations=model["iterations"],
                training_gradient=model["training_gradient"]))
        est["among_minus_within"]=est["among"]-est["within"]
        jks["among_minus_within"]=jks["among"]-jks["within"]
        be["among_minus_within"]=[x-y for x,y in zip(be["among"],be["within"])]
        for lev in (*LEVELS,"among_minus_within"):
            for k,term in enumerate(("climate_slope_at_reference_distance","climate_by_log_distance")):
                for j,trait in enumerate(ENDS):
                    val=float(est[lev][k,j]);loob=jks[lev][:,k,j]
                    se,lo,hi,p=jack_interval(val,loob)
                    q1,q2=(float(x[k,j]) for x in be[lev])
                    num=bool(abs(q1-q2)<=NUM_TOL)
                    # Full-scope fits descriptive; joint inference on overlap only.
                    primary=scope=="overlap"
                    res.append(dict(scope=scope,level=lev,trait=trait,term=term,beta=val,
                        jack_se=se,lo=lo,hi=hi,p=p if primary and gate and num else np.nan,
                        bank1=q1,bank2=q2,quadrature_pass=num,overlap_balance_pass=gate,
                        primary=primary,reference_distance_km=float(np.expm1(ref*GEOSCALE))))
    f=pd.DataFrame(res);f["holm24"]=np.nan
    ix=f.index[f.primary]
    assert len(ix)==24
    p=f.loc[ix,"p"]
    f.loc[ix,"holm24"]=np.where(p.notna(),multipletests(p.fillna(1),method="holm")[1],np.nan)
    assert len(f)==48
    return f,balance,pd.DataFrame(diags)

def location_operator(g,u):
    n=g["n"]
    if n<2:return np.zeros((10,10)),np.zeros((10,n))
    i,j=A.indices(n,n,True,u)
    dx=g["x"][i]-g["x"][j]
    _,gg=geo_climate(g,g,i,j)
    X=np.column_stack([dx,dx*(gg-R2_REF)[:,None]])
    mass=1./len(i)
    xx=mass*X.T@X
    L=np.stack([mass*(np.bincount(i,weights=X[:,k],minlength=n)-np.bincount(j,weights=X[:,k],minlength=n)) for k in range(10)])
    np.testing.assert_allclose(L.sum(1),0.,atol=1e-10)
    np.testing.assert_allclose(L@g["y"],mass*X.T@(g["y"][i]-g["y"][j]),atol=1e-10)
    return xx,L

def projected_gp(t,L,ratio,scale):
    n=t["n"];rr=[np.arange(n)];cc=[np.arange(n)];vv=[np.ones(n)]
    D=np.empty(n)
    for start,end,idx,ok,d,dd in t["chunks"]:
        m=idx.shape[1]
        if not m:
            D[start:end]=1.+ratio;continue
        K=ratio*H.matern(dd,scale)*ok[:,:,None]*ok[:,None,:]
        K[:,np.arange(m),np.arange(m)]+=1.
        c=ratio*H.matern(d,scale)*ok
        alpha=np.linalg.solve(K,c[:,:,None])[:,:,0]
        D[start:end]=1.+ratio-np.sum(alpha*c,axis=1)
        ii=np.broadcast_to(np.arange(start,end)[:,None],idx.shape)
        rr.append(ii[ok]);cc.append(idx[ok]);vv.append(-alpha[ok])
    assert np.isfinite(D).all() and (D>0).all()
    U=coo_matrix((np.concatenate(vv),(np.concatenate(rr),np.concatenate(cc))),shape=(n,n)).tocsr()
    z=spsolve_triangular(U.T.tocsr(),L.T,lower=False,unit_diagonal=True)
    return (z.T*D)@z

def model_covariance(T,gs,L,theta,nugget,orders):
    ratios=np.exp(theta[:4]);ratio,scale=np.exp(theta[4:6])
    cov=np.zeros((10,10));sections=defaultdict(lambda:np.zeros((10,5)))
    for t,g,l,order in zip(T,gs,L,orders,strict=True):
        # Each coordinate's contrast mass is divided among its observations.
        l=(l[:,g["inv"]]/g["count"][g["inv"]])[...,order]
        np.testing.assert_allclose(l.sum(1),0,atol=1e-9)
        f=l@t["A"][:,6:11]
        cov+=projected_gp(t,l,ratio,scale)+ratios[1]*f@f.T
        if t["group"][0]=="known":sections[t["group"]]+=f
    for f in sections.values():cov+=ratios[3]*f@f.T
    cov=nugget*(cov+cov.T)/2
    assert np.linalg.eigvalsh(cov).min()>-1e-9
    return cov

def lock_table():
    out=[]
    for line in LOCK.read_text().splitlines():
        if not line.startswith("|"):continue
        s=[v.strip() for v in line.strip("|").split("|")]
        if len(s)!=5 or s[0] not in G.TRAITS or s[1] not in B.AXES:continue
        for lev,cell in zip(("among_taxa","within_taxon","among_minus_within"),s[2:]):
            b,p=map(float,cell.split("/"))
            out.append(dict(trait=s[0],axis=s[1],level=lev,beta_ref=b,p_ref=p))
    assert len(out)==45
    return pd.DataFrame(out)

def r2(trait,i,df,roster,mean,sd,raw,mp,old_v):
    # Reuse the exact V18 observation cohort/order and archived covariance.
    taxa,_=G.prepare(df,trait,mean,sd)
    keys=list(df.groupby("accepted_key",sort=True).groups)
    lab=resolve(raw,keys,mp);seed=20261208+10000*i
    allT=H.prepare(taxa,lab,seed,H.M)
    ix=[j for j,k in enumerate(keys) if k in roster]
    assert len(ix)==242
    T=[allT[j] for j in ix];gs=[build(taxa[j]["z"],taxa[j]["geo"],lab[j]) for j in ix]
    orders=[np.random.default_rng(seed+j).permutation(taxa[j]["n"]) for j in ix]
    bl=block_labels(lab[ix]);n=sum(t["n"] for t in T)
    assert n==A.EXPECTED[i+1]
    theta=M.reference_theta(old_v,trait,"vecchia15")
    ratios=np.exp(theta[:4]);ratio,scale=np.exp(theta[4:6])
    grams=[H.vecchia_gram(t,ratio,scale) for t in T]
    blocks,ld=V.blocks(T,grams,ratios)
    old=V.fit(blocks,ld,n)
    assert old["g"]==152
    replay=V.emit(old,trait,"common242_original")
    del allT,taxa,grams,blocks;gc.collect()
    banks=[]
    for off in (31,32):
        u=bank(2,12,off)
        banks.append([location_operator(g,u) for g in gs])
    xx=[(a[0]+b[0])/2 for a,b in zip(*banks,strict=True)]
    L=[(a[1]+b[1])/2 for a,b in zip(*banks,strict=True)]
    rhs=[l@g["y"] for l,g in zip(L,gs,strict=True)]
    A0=sum(xx);B0=sum(rhs);coef,cond=matrix_fit(A0,B0)
    assert np.isfinite(coef).all()
    bb=[]
    for k in (0,1):
        a=sum(v[0] for v in banks[k]);b=sum(v[1]@g["y"] for v,g in zip(banks[k],gs))
        bb.append(matrix_fit(a,b)[0][:,0])
    groups=sorted(set(bl));loo=[]
    for k in groups:
        ids=np.flatnonzero(bl==k)
        loo.append(matrix_fit(A0-sum(xx[j] for j in ids),B0-sum(rhs[j] for j in ids))[0][:,0])
    loo=np.stack(loo)
    L=[np.linalg.solve(A0,v) for v in L]
    np.testing.assert_allclose(sum(l@g["y"] for l,g in zip(L,gs)),coef,atol=1e-10)
    cv=model_covariance(T,gs,L,theta,old["nugget"],orders)
    rows=[]
    for j in range(10):
        val=float(coef[j,0]);se,lo,hi,p=jack_interval(val,loo[:,j])
        num=bool(abs(bb[0][j]-bb[1][j])<=NUM_TOL)
        m_se=float(np.sqrt(max(cv[j,j],0.)))
        z=norm.ppf(.975)
        rows.append(dict(trait=trait,axis=B.AXES[j%5],term="slope_at_reference_distance" if j<5 else "climate_by_log_distance",
            beta=val,jack_se=se,jack_lo=lo,jack_hi=hi,jack_p=p if num else np.nan,
            conditional_model_se=m_se,model_lo=val-z*m_se,model_hi=val+z*m_se,
            model_p=float(2*norm.sf(abs(val/m_se))) if num and m_se>0 else np.nan,
            bank1=bb[0][j],bank2=bb[1][j],quadrature_pass=num,
            reference_distance_km=float(np.expm1(R2_REF*GEOSCALE))))
    diagnostic=dict(trait=trait,records=n,candidate_taxa=len(gs),distinct_locations=sum(g["n"] for g in gs),
        within_location_groups=sum(g["n"]>=2 for g in gs),
        nonconstant_climate_groups=sum(np.any(np.ptp(g["x"],axis=0)>1e-12) for g in gs),
        blocks=len(groups),valid_delete_blocks=int(np.isfinite(loo).all(1).sum()),
        condition=cond,fixed_gp_scale_km=scale,original_v18_nugget=old["nugget"],
        max_bank_difference=float(np.max(abs(bb[0]-bb[1]))))
    return rows,diagnostic,replay

def selftest():
    rng=np.random.default_rng(41)
    geo=rng.uniform([-30,-50],[30,50],(20,2))
    x=rng.normal(size=(20,5));b=rng.normal(size=5)
    y=x@b
    g=build(np.column_stack([x,y]),geo,"unmapped")
    xx,L=location_operator(g,bank(2,12,0))
    np.testing.assert_allclose(np.linalg.solve(xx,L@g["y"])[:,0],np.r_[b,np.zeros(5)],atol=1e-10)
    raw=dict(z=np.column_stack([x[:14],y[:14]]),geo=geo[:14])
    t=H.prepare([raw],np.array(["unmapped"]),11,13)[0]
    order=np.random.default_rng(11).permutation(14)
    p=B.xyz(raw["geo"])[order]
    d=np.linalg.norm(p[:,None,:]-p[None,:,:],axis=2)*H.EARTH
    L=rng.normal(size=(10,14));L-=L.mean(1,keepdims=True)
    cv=np.eye(14)+.7*H.matern(d,800.)
    np.testing.assert_allclose(projected_gp(t,L,.7,800.),L@cv@L.T,atol=1e-9)
    g0=build(np.vstack([np.column_stack([x[:2],np.repeat([[1.],[4.]],1,axis=0)]),np.r_[x[0],3.]]),np.vstack([geo[:2],geo[0]]),"a")
    i,j,p,q,w=draw_records(g0,g0,True,bank(4,8,0))
    assert (i!=j).all() and len(w)==2
    np.testing.assert_allclose(w,[.5,.5])
    print("PASS signed location contrast and dense GP projection identities; equal-coordinate record weights",flush=True)

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--self-test",action="store_true")
    for k in ("source","receipt","out"):ap.add_argument("--"+k,type=Path)
    a=ap.parse_args();selftest()
    if a.self_test:return
    assert a.source is not None and a.receipt is not None and a.out is not None
    d,prov=load_source(a.source,a.receipt,B.EXTRA)
    assert len(d)==157822 and d.accepted_key.nunique()==242
    roster=set(d.accepted_key);_,mean,sd=B.prepare(d,"photo_equal")
    raw=pd.read_csv(a.source,usecols=["accepted_key","taxon_name"],low_memory=False)
    tab=pd.read_csv(S.MAP);assert len(tab)==174 and tab.species.is_unique
    mp=dict(zip(tab.species,tab.scheme+":"+tab.section))
    taxa,_=G.prepare(d,"joint",mean,sd)
    keys=list(d.groupby("accepted_key",sort=True).groups)
    lab=resolve(raw,keys,mp);bl=block_labels(lab)
    gs=[build(t["z"],t["geo"],s) for t,s in zip(taxa,lab,strict=True)]
    assert len(set(bl))==152 and sum(g["n"] for g in gs)==155664
    f1,balance,d1=r1(gs,bl)
    print("PASS all-group R1 full and continuous-overlap fits",flush=True)
    del gs,taxa;gc.collect()
    single,_=trait_cohorts(a.source)
    _,old_v=M.reference_tables()
    rows=[];dg=[];replay=[]
    for i,trait in enumerate(G.TRAITS):
        rr,dd,rp=r2(trait,i,single[trait],roster,mean,sd,raw,mp,old_v)
        rows+=rr;dg.append(dd);replay+=rp
        print("PASS signed continuous-distance R2 and V18 covariance replay",trait,flush=True)
    rep=pd.DataFrame(replay)
    for _,ix in rep.groupby("uncertainty").groups.items():
        assert len(ix)==45;rep.loc[ix,"holm"]=multipletests(rep.loc[ix,"p"],method="holm")[1]
    ck=rep[rep.uncertainty=="block_score"].merge(lock_table(),on=["trait","axis","level"],validate="one_to_one")
    assert len(ck)==45
    np.testing.assert_allclose(ck.beta,ck.beta_ref,atol=5.1e-7,rtol=0)
    np.testing.assert_allclose(ck.holm,ck.p_ref,rtol=2e-6,atol=1e-10)
    assert int((rep[rep.uncertainty=="block_score"].holm<.05).sum())==8
    assert int((rep[rep.uncertainty=="delete_modeled_block"].holm<.05).sum())==5
    f2=pd.DataFrame(rows)
    assert len(f2)==30
    for name in ("jack","model"):
        p=f2[name+"_p"]
        f2[name+"_holm30"]=np.where(p.notna(),multipletests(p.fillna(1),method="holm")[1],np.nan)
    a.out.mkdir(parents=True,exist_ok=False)
    for name,df in (("r1_relationships",f1),("r1_overlap_balance",balance),("r1_diagnostics",d1),
                    ("r2_signed",f2),("r2_diagnostics",pd.DataFrame(dg))):
        assert not set(df)&{"accepted_key","taxon_name","latitude","longitude","obs_id"}
        df.to_csv(a.out/(name+".csv"),index=False)
        print(name.upper()+"_BEGIN\n"+df.to_csv(index=False,float_format="%.10g")+name.upper()+"_END",flush=True)
    (a.out/"receipt.json").write_text(json.dumps(dict(status="PURPOSE_FIRST_MODEL_COMPLETE",source=prov,
        roster=242,all_among_groups=29161,within_joint_groups=206,
        original_v18_replayed=45,original_v18_support=[8,5],
        r1_primary_family=24,r2_primary_family=30,r1_overlap_balance_threshold=BAL_TOL,
        quadrature_coefficient_tolerance=NUM_TOL,
        r2_reference_km=float(np.expm1(R2_REF*GEOSCALE)),
        r1="Euclidean trait distance vs climate RMS, scaled log1p geographic distance, and their interaction; full and balanced-propensity overlap target; fixed covariate weights, block jackknife",
        r2="signed observed within-taxon distinct-location contrasts vs five climate differences and five distance interactions; equal taxon mass, continuous separation, shared section/taxon block jackknife and conditional V18 covariance projection",
        inference_limits="Post-result redesign on same source. Overlap weighting targets modeled continuous overlap, not exact common support or causal adjustment. Pointwise jackknife approximations conditional on support and weights, with Holm families. R2 Gaussian covariance sensitivity assumes fixed archived within-taxon V18 covariance, not calibrated for misspecified mean or shared cross-taxon geography. No independent pair likelihood, no phylogenetic or observer correction, no verified population means. All coefficient banks retained; failed numerical or balance gates suppress inference rather than select an alternative specification.",
        v18_unchanged=True,part2_unchanged=True,no_raw_export=True),indent=2)+"\n")
if __name__=="__main__":main()
