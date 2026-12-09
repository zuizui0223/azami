"""V14.3 sampled-location field projection. Frozen phase-2 support and model.
No primary hypothesis tests, no geographic grids, no protected outputs.
"""
import argparse
import json
import gc
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix
from analysis.v5 import v143_continuous_field_gate as F
from analysis.v4 import s1_h3_climate_analogue_alignment as h
from analysis.v4.s1_climate_trait_hypervolume import CLIMATE,PHENOTYPE

AXES=("annual_rain","mean_temperature","radiation","temperature_seasonality","precipitation_seasonality")
COLS=list(CLIMATE)+["chelsa_bio04","chelsa_bio15"]+list(PHENOTYPE)
METRICS=("joint",)+F.TRAITS
B=128
ND=24
THRESH=h.CLIMATE_ANALOG_Z*np.sqrt(5/3)
SEED=20261209

def locmean(z,idx,n):
    w=np.bincount(idx,minlength=n)
    return np.column_stack([np.bincount(idx,weights=z[:,j],minlength=n)/w for j in range(z.shape[1])])

def prepare(frame):
    groups=list(frame.groupby("accepted_key",sort=True))
    mean=np.mean([g[COLS].to_numpy(float).mean(0) for _,g in groups],axis=0)
    sd=np.sqrt(np.mean([(g[COLS].to_numpy(float)**2).mean(0) for _,g in groups],axis=0)-mean**2)
    assert np.isfinite(sd).all() and (sd>0).all()
    rng=np.random.default_rng(SEED)
    data=[];maxdiff=0.
    for _,g in groups:
        geo=g[["latitude","longitude"]].to_numpy(float)
        geo[:,1]=(geo[:,1]+180)%360-180;geo[np.abs(geo[:,0])==90,1]=0
        sites,idx=np.unique(geo,axis=0,return_inverse=True)
        p=F.xyz(sites);z=(g[COLS].to_numpy(float)-mean)/sd
        a=locmean(z,idx,len(sites))
        maxdiff=max(maxdiff,float(np.max(np.abs(z[:,:5]-a[idx,:5]))))
        order=rng.permutation(len(z))
        sec=int(np.argmax(np.bincount(h.geographic_sector(sites[:,1]),minlength=3)))
        data.append(dict(p=p,site=a,sector=sec,obs_p=p[idx[order]],obs_y=z[order,5:]))
    return data,mean,sd,maxdiff

def graph(data):
    ids=[i for i,t in enumerate(data) if len(t["p"])>=8]
    eligible=[data[i] for i in ids]
    k=len(eligible)
    sectors=np.array([t["sector"] for t in eligible])
    rng=np.random.default_rng(20261109)
    picks=[[rng.choice(len(t["p"]),8,replace=False) for t in eligible] for _ in range(ND)]
    used=[np.unique(np.concatenate([v[i] for v in picks])) for i in range(k)]
    offs=np.r_[0,np.cumsum([len(a) for a in used])]
    X=np.concatenate([t["site"][p,:5] for t,p in zip(eligible,used,strict=True)])
    u,v=np.triu_indices(8,1)
    edge={z:[] for z in ("within","among")}
    L=np.zeros((5,len(X)));draws=[];within_ids=set();among_ids=set();counts=[]
    for ix in picks:
        p=np.stack([np.searchsorted(a,b)+o for a,b,o in zip(used,ix,offs[:-1],strict=True)])
        x=X[p]
        pair,sup=h.matched_pairs(x,np.zeros((k,8,3)),sectors,THRESH)
        if sup["status"]!="qualified":continue
        i,j=pair["i"],pair["j"];n=len(i)
        near=np.linalg.norm(x[:,u]-x[:,v],axis=-1)<=THRESH
        ok=(near.sum(1)>=2)&(near.sum(1)<len(u));a=np.flatnonzero(ok)
        if len(a)==0:continue
        within_ids.update(a.tolist());among_ids.update(np.r_[i,j].tolist())
        w=(1/len(u)-near[a]/near[a].sum(1)[:,None])/len(a)
        edge["within"].append((p[a][:,u].ravel(),p[a][:,v].ravel(),w.ravel()))
        mask=pair["mask"]
        w=(1/64-mask/mask.sum((1,2))[:,None,None])/n
        edge["among"].append((np.broadcast_to(p[i,:,None],mask.shape).ravel(),
                              np.broadcast_to(p[j,None,:],mask.shape).ravel(),w.ravel()))
        degree=np.bincount(np.r_[i,j],minlength=k)
        xc=x-x.mean(1,keepdims=True)
        for a0 in range(k):
            L[:,p[a0]]+=xc[a0].T*(degree[a0]/(8*n))
        draws.append((p,xc,i,j))
        counts.append(n)
    if len(draws)<h.MIN_SUCCESSFUL_DRAWS:raise ValueError("Insufficient frozen climate pair support")
    L/=len(draws)
    A=L@X;A=(A+A.T)/2
    if np.linalg.cond(A)>=1e8:raise ValueError("Frozen field projection rank gate")
    L=np.linalg.solve(A,L)
    np.testing.assert_allclose(L@X,np.eye(5),atol=1e-9)
    for lo,hi in zip(offs[:-1],offs[1:]):np.testing.assert_allclose(L[:,lo:hi].sum(1),0,atol=1e-9)
    edges={}
    for name,parts in edge.items():
        a,b,w=map(np.concatenate,zip(*parts))
        lo=np.minimum(a,b);hi=np.maximum(a,b)
        key=lo.astype(np.int64)*len(X)+hi
        keys,inv=np.unique(key,return_inverse=True)
        ww=np.bincount(inv,weights=w)/len(draws)
        assert abs(ww.sum())<1e-9
        nz=np.abs(ww)>1e-16
        edges[name]=(keys[nz]//len(X),keys[nz]%len(X),ww[nz])
    return ids,used,offs,X,L,edges,draws,dict(eligible_taxa=k,qualified_draws=len(draws),
           within_contributors=len(within_ids),among_contributors=len(among_ids),
           mean_cross_pairs=float(np.mean(counts)),minimum_cross_pairs=min(counts),
           integration_locations=len(X),condition=float(np.linalg.cond(A)),
           within_edges=len(edges["within"][0]),among_edges=len(edges["among"][0]))

def response_factor(t,r,tau):
    n=len(t["y"]);rr=[np.arange(n)];cc=[np.arange(n)];vv=[np.ones(n)];D=np.empty(n)
    for lo,hi,j,ok,d,dd in t["chunks"]:
        m=j.shape[1]
        if not m:D[lo:hi]=1+tau;continue
        K=F.matern(dd,r)*ok[:,:,None]*ok[:,None,:]
        K[:,np.arange(m),np.arange(m)]+=tau+(~ok)
        c=F.matern(d,r)*ok
        a=np.linalg.solve(K,c[...,None])[...,0]
        D[lo:hi]=1+tau-np.sum(a*c,axis=1)
        rr.append(np.broadcast_to(np.arange(lo,hi)[:,None],j.shape)[ok]);cc.append(j[ok]);vv.append(-a[ok])
    assert np.all(D>0)
    U=coo_matrix((np.concatenate(vv),(np.concatenate(rr),np.concatenate(cc))),shape=(n,n)).tocsr()
    u=U@np.ones(n);info=float(u@(u/D));w=np.asarray(U.T@(u/D))/info
    return U,D,w,info

def innovation(U,D,n,chol,rng):
    e=rng.standard_normal((len(D),n*3))*np.sqrt(D)[:,None]
    z=F.solve(U,e).reshape(len(D),n,3)
    return z@chol.T

def sample(t,q,field,i,rng):
    r,tau=field["range_km"],field["tau"];chol=np.linalg.cholesky(field["Sigma"])
    U,H,D=F.latent_factor(t["p"],q,r,tau)
    mu,c=F.posterior(U,H,D,t["y"],field["mus"][i],field["info"][i])
    V,E,w,info=response_factor(t,r,tau)
    np.testing.assert_allclose(info,field["info"][i],rtol=1e-8,atol=1e-9)
    np.testing.assert_allclose(w@t["y"],field["mus"][i],rtol=1e-7,atol=1e-8)
    def latent_noise(n):
        e=innovation(U,D,n,chol,rng)
        e+=c[:,None,None]*(rng.normal(size=(n,3))@chol.T)[None,:,:]/np.sqrt(info)
        return e
    post=[];null=[]
    for j in range(0,B,16):
        n=min(16,B-j)
        post.append((mu[:,None,:]+latent_noise(n)).transpose(1,0,2))
        y=innovation(V,E,n,chol,rng)+field["mus"][i]
        sim_mu=np.einsum("n,nbk->bk",w,y)
        m=F.solve(U,H@y.reshape(len(E),n*3)).reshape(len(D),n,3)+c[:,None,None]*sim_mu
        null.append((m+latent_noise(n)).transpose(1,0,2))
    return mu,np.concatenate(post),np.concatenate(null)

def distance_stat(y,edges):
    # draw x target x trait; compute weighted all-minus-analogue distance.
    out=np.zeros((len(y),2,4))
    for h0,name in enumerate(("within","among")):
        a,b,w=edges[name]
        for i in range(0,len(y),8):
            for j in range(0,len(w),8192):
                k=slice(j,j+8192);d=y[i:i+8,a[k],:]-y[i:i+8,b[k],:]
                out[i:i+8,h0,0]+=np.linalg.norm(d,axis=-1)@w[k]
                out[i:i+8,h0,1:]+=np.einsum("bec,e->bc",np.abs(d),w[k])
    return out

def r2_delete(draws,y):
    k=len(draws[0][0]);xx=np.zeros((k,5,5));xy=np.zeros((k,5,3))
    for p,xc,i,j in draws:
        A=np.einsum("kna,knb->kab",xc,xc)/8
        Y=np.einsum("kna,knb->kab",xc,y[p])/8
        for d in range(k):
            good=(i!=d)&(j!=d)
            if not good.any():raise ValueError("Deletion no pair support")
            w=np.bincount(np.r_[i[good],j[good]],minlength=k)/good.sum()
            xx[d]+=np.einsum("k,kij->ij",w,A)
            xy[d]+=np.einsum("k,kij->ij",w,Y)
    assert np.all(np.linalg.cond(xx)<1e8)
    z=np.linalg.solve(xx,xy)
    return np.sqrt((k-1)/k*np.sum((z-z.mean(0))**2,axis=0))

def summarize(v,n):
    lo,hi=np.quantile(v,[.025,.975]);nl,nh=np.quantile(n,[.025,.975])
    return dict(draw_mean=float(np.mean(v)),conditional_lo=float(lo),conditional_hi=float(hi),
         null_mean=float(np.mean(n)),null_lo=float(nl),null_hi=float(nh),
         draw_minus_null_mean=float(np.mean(v)-np.mean(n)),
         posterior_bank_difference=float(abs(v[:B//2].mean()-v[B//2:].mean())),
         null_bank_difference=float(abs(n[:B//2].mean()-n[B//2:].mean())))

def selftest():
    F.selftest()
    rng=np.random.default_rng(59);p=rng.normal(size=(15,3))*100
    y=rng.normal(size=(len(p),3));r=200.;tau=.5
    t=F.prep(p,y,30)
    U,D,w,info=response_factor(t,r,tau)
    K=F.matern(F.distances(p,p),r)+tau*np.eye(len(p))
    W=F.solve(U,np.diag(np.sqrt(D)))
    np.testing.assert_allclose(W@W.T,K,atol=1e-9)
    ww=np.linalg.solve(K,np.ones(len(p)));ww/=ww.sum()
    np.testing.assert_allclose(w,ww,atol=1e-9)
    a=rng.normal(size=(2,5,3))
    ee={"within":(np.array([0,1]),np.array([2,3]),np.array([.5,-.5])),
        "among":(np.array([0,1]),np.array([3,4]),np.array([.5,-.5]))}
    s=distance_stat(a,ee)
    np.testing.assert_allclose(s[:,0,0],.5*(np.linalg.norm(a[:,0]-a[:,2],axis=1)-np.linalg.norm(a[:,1]-a[:,3],axis=1)))
    print("PASS response-null covariance and distance contrast algebra",flush=True)

def evaluate(frame,out):
    selftest()
    assert (len(frame),frame.accepted_key.nunique())==(157822,242)
    data,mean,sd,maxdiff=prepare(frame)
    ids,used,offs,X,L,edges,draws,support=graph(data)
    print("FIELD_GRAPH",json.dumps(support),flush=True)
    T=[F.prep(t["obs_p"],t["obs_y"]) for t in data]
    field=F.fit(T)
    if not (field["both_converged"] and not field["at_boundary"] and field["start_objective_gap"]<2):
        raise ValueError("Prespecified full-field convergence gate not passed")
    rng=np.random.default_rng(SEED+200)
    raw=[];m=[];post=[];null=[]
    for i,u in zip(ids,used,strict=True):
        raw.append(data[i]["site"][u,5:])
        a,b,c=sample(T[i],data[i]["p"][u],field,i,rng)
        m.append(a);post.append(b);null.append(c)
    del T;gc.collect()
    raw=np.concatenate(raw);m=np.concatenate(m)
    post=np.concatenate(post,axis=1);null=np.concatenate(null,axis=1)
    assert np.isfinite(post).all() and np.isfinite(null).all()
    R=distance_stat(raw[None],edges)[0];M=distance_stat(m[None],edges)[0]
    P=distance_stat(post,edges);N=distance_stat(null,edges)
    r1=[]
    for j,level in enumerate(("within","among")):
        for k,trait in enumerate(METRICS):
            r1.append(dict(level=level,trait=trait,raw_exact_site=float(R[j,k]),
                field_mean=float(M[j,k]),**summarize(P[:,j,k],N[:,j,k])))
    R=L@raw;M=L@m
    P=np.einsum("ij,bjk->bik",L,post);N=np.einsum("ij,bjk->bik",L,null)
    SE=r2_delete(draws,m)
    r2=[]
    for j,axis in enumerate(AXES):
        for k,tr in enumerate(F.TRAITS):
            r2.append(dict(axis=axis,trait=tr,raw_exact_site=float(R[j,k]),
                field_mean=float(M[j,k]),delete_taxon_se=float(SE[j,k]),
                delete_taxon_lo=float(M[j,k]-1.96*SE[j,k]),delete_taxon_hi=float(M[j,k]+1.96*SE[j,k]),
                **summarize(P[:,j,k],N[:,j,k])))
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    for name,rows in (("r1",r1),("r2",r2)):
        z=pd.DataFrame(rows);z.to_csv(out/(name+".csv"),index=False)
        print(name.upper()+"_BEGIN\n"+z.to_csv(index=False,float_format="%.10g")+name.upper()+"_END",flush=True)
    diag={k:field[k] for k in ("range_km","tau","converged","both_converged","start_objective_gap","at_boundary","df")}
    diag["trait_covariance"]=field["Sigma"].tolist()
    receipt=dict(status="CONTINUOUS_FIELD_ASSOCIATIONS_COMPLETE",source_records=len(frame),
        candidate_taxa=len(data),distinct_locations=sum(len(t["p"]) for t in data),
        max_same_coordinate_climate_discrepancy_z=maxdiff,fit=diag,comparison=support,
        common_mean=mean.tolist(),common_sd=sd.tolist(),joint_draws=B,
        limitations="Sampled coordinates, fixed rarefactions and historical climate-pair gates; plug-in common GP parameters and conditional latent uncertainty; spatial null reference not a calibrated test; no full phylogeny/shared geography or observer correction; no original V14.3 point or inference replacement.")
    (out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("FIELD_ASSOCIATION_RECEIPT_BEGIN\n"+json.dumps(receipt)+"\nFIELD_ASSOCIATION_RECEIPT_END",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true",required=True);p.parse_args();selftest()
