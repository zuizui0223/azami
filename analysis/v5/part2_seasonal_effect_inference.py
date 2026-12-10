"""Direct associations and algebraic decomposition; exact PR237 model replay."""
import argparse,json,hashlib,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.sparse.linalg import splu
from scipy.stats import t as student_t
from analysis.v5 import part2_continuous_seasonal_field as M
from analysis.v5 import part2_matched_seasonal_hierarchy as H
from analysis.v5 import part2_native_repertoire_breadth as B
from analysis.v5 import part2_seasonal_climate_clock as clock

OUT=B.ROOT/"part2_seasonal_effect_inference"
AXES=tuple("annual_"+a for a in H.AXES)+tuple("deviation_"+a for a in H.AXES)+tuple("deviation_minus_annual_"+a for a in H.AXES)
RANGES=("native","introduced")
SCOPES=RANGES+("introduced_minus_native",)
COMP=("space_calendar","annual","seasonal","residual")
ARTIFACTS={"arvense":(16377712153,"028695e2a218ee4919f1f97e3af80b53b7097c1ccb3f8e0a505ac136d63fbe22"),
           "vulgare":(16378745203,"b1b7a9c746f459e5674db923daa6841a51bf7600040087da249a52f45cad5863")}

def expand(v):
    return np.concatenate([v,v[...,3:6,:]-v[...,:3,:]],axis=-2)

def fit(X,y,w,with_scores=False):
    q=X.multiply(np.sqrt(w)[:,None]).tocsr()
    G=(q.T@q).tocsc()+sparse.eye(X.shape[1],format="csc")
    rhs=np.asarray(X.T@(w[:,None]*y))
    lu=splu(G);b=lu.solve(rhs);e=y-X@b
    grad=np.asarray(X.T@(w[:,None]*e))-b
    rel=float(np.max(abs(grad))/max(1.,np.max(abs(rhs))))
    assert np.isfinite(b).all() and rel<=1e-8,"UNCERTIFIED_RIDGE"
    if not with_scores:return expand(b[-6:]),rel
    target=np.zeros((X.shape[1],6));target[-6:]=np.eye(6)
    inv=lu.solve(target)
    np.testing.assert_allclose(G@inv,target,atol=2e-8,rtol=1e-8)
    score=(w[:,None,None]*(X@inv)[:,:,None]*e[:,None,:])
    # Total training mass fixed in multiplier derivative; sum score = zero.
    pen=inv.T@b
    score-=w[:,None,None]/w.sum()*pen[None,:,:]
    np.testing.assert_allclose(score.sum(0),0,atol=1e-7)
    return b,expand(score),rel

def group_sums(a,keys):
    _,iv=np.unique(keys,return_inverse=True,axis=0 if np.asarray(keys).ndim==2 else None)
    z=np.zeros((int(iv.max())+1,)+a.shape[1:])
    np.add.at(z,iv,a)
    return z

def cluster_var(a,keys):
    v=group_sums(a,keys);n=len(v)
    if n<2:return np.full(a.shape[1:],np.nan),n
    return n/(n-1)*np.sum(v*v,axis=0),n

def uncertainty(scores,block,u):
    vb,nb=cluster_var(scores,block)
    vu,nu=cluster_var(scores,u)
    joint=np.column_stack([block,pd.factorize(u,sort=True)[0]])
    vx,nx=cluster_var(scores,joint)
    v2=vb+vu-vx
    # Tiny negative roundoff only; negative cluster variance is unavailable.
    v2=np.where(v2>=0,v2,np.where(v2>=-1e-14,0,np.nan))
    return (vb,vu,v2),(nb,nu,nx)

def decompose(z,X,b,w):
    v=z[:,-3:];w=w/w.sum()
    a=z[:,:3]@b[-6:-3];d=z[:,3:6]@b[-3:]
    nuisance=X[:,:-6]@b[:-6]
    e=v-nuisance-a-d
    parts=np.stack([nuisance,a,d,e],axis=1)
    np.testing.assert_allclose(parts.sum(1),v,atol=1e-10)
    mu=np.einsum("i,ijk->jk",w,parts)
    centered=parts-mu
    cov=np.einsum("i,ijk,ilk->jlk",w,centered,centered)
    total=np.einsum("i,ij->j",w,(v-w@v)**2)
    np.testing.assert_allclose(cov.sum((0,1)),total,atol=1e-9)
    np.testing.assert_allclose(mu.sum(0),w@v,atol=1e-10)
    return mu,cov,total,w@z[:,:6],w@v

def load_reference(path,sp):
    aid,sha=ARTIFACTS[sp]
    assert hashlib.sha256(path.read_bytes()).hexdigest()==sha,"ORIGINAL_AGGREGATE_HASH"
    with zipfile.ZipFile(path) as a:
        assert a.testzip() is None
        names=[n for n in a.namelist() if n.endswith("coefficients.csv")]
        assert len(names)==1
        ref=pd.read_csv(a.open(names[0]))
    ref=ref[ref.model=="annual_plus_deviation"].copy()
    assert len(ref)==72 and not ref.duplicated(["weight","train_range","axis","trait"]).any()
    return ref

def run(f,z,X,ref):
    y=z[:,-3:];geo=f[["latitude","longitude"]].to_numpy(float)
    block=M.F.block(geo);u=f.user_id.astype(str).to_numpy();rg=f.range_state.to_numpy()
    blocks=np.unique(block);nblocks=len(blocks)
    out={k:[] for k in ("effects","decomposition","mean_difference","mean_split","replay","support")}
    for weight in M.WEIGHTS:
        fits=[];components=[];ws=[]
        for state in RANGES:
            ix=rg==state;w=M.train_weights(u[ix],weight)
            b,s,rel=fit(X[ix],y[ix],w,True)
            v=expand(b[-6:])
            fits.append((v,s,rel,b));ws.append(w)
            components.append(decompose(z[ix],X[ix],b,w))
            rr=ref[(ref.weight==weight)&(ref.train_range==state)]
            maxdiff=0.
            for i,axis in enumerate(AXES[:6]):
                for j,trait in enumerate(H.TRAITS):
                    old=rr[(rr.axis==axis)&(rr.trait==trait)].coefficient
                    assert len(old)==1
                    maxdiff=max(maxdiff,abs(v[i,j]-float(old.iloc[0])))
            assert maxdiff<=1e-8,"ORIGINAL_COEFFICIENT_REPLAY"
            out["replay"].append(dict(weight=weight,range_state=state,max_difference=maxdiff,relative_gradient=rel))
        # Exact geographic deletion refits, paired over ranges; no weight rebalancing.
        deleted=np.full((nblocks,3,9,3),np.nan)
        fail=0
        for k,bb in enumerate(blocks):
            v=[]
            for r,state in enumerate(RANGES):
                ix=rg==state;take=block[ix]!=bb
                if not take.any():
                    v.append(np.full((9,3),np.nan));fail+=1;continue
                if take.all():v.append(fits[r][0]);continue
                try:
                    a,rel=fit(X[ix][take],y[ix][take],ws[r][take])
                    v.append(a)
                except (ValueError,RuntimeError,AssertionError,np.linalg.LinAlgError):
                    v.append(np.full((9,3),np.nan));fail+=1
            deleted[k,0]=v[0];deleted[k,1]=v[1];deleted[k,2]=v[1]-v[0]
        print("DELETION_COMPLETE",weight,nblocks,fail,flush=True)
        for r,scope in enumerate(SCOPES):
            if r<2:
                take=rg==scope;score=fits[r][1];p=fits[r][0]
                min_blocks=len(np.unique(block[take]))
            else:
                take=np.ones(len(f),bool);score=np.zeros((len(f),9,3))
                score[rg=="native"]=-fits[0][1];score[rg=="introduced"]=fits[1][1]
                p=fits[1][0]-fits[0][0]
                min_blocks=min(len(np.unique(block[rg==v])) for v in RANGES)
            vs,ns=uncertainty(score,block[take],u[take])
            crit=float(student_t.ppf(.975,min(min_blocks,ns[0],ns[1])-1)) if min_blocks>=8 and ns[1]>=8 else np.nan
            out["support"].append(dict(weight=weight,scope=scope,records=int(take.sum()),blocks=ns[0],observers=ns[1],
                block_observer_clusters=ns[2],min_range_blocks=min_blocks,union_deletions=nblocks,
                failed_range_deletion_fits=fail))
            for i,axis in enumerate(AXES):
                for j,trait in enumerate(H.TRAITS):
                    row=dict(weight=weight,scope=scope,axis=axis,trait=trait,estimate=p[i,j])
                    for name,var in zip(("block","observer","two_way"),vs):
                        se=np.sqrt(var[i,j]);row[name+"_se"]=se
                        row[name+"_lo"]=p[i,j]-crit*se;row[name+"_hi"]=p[i,j]+crit*se
                    d=deleted[:,r,i,j];d=d[np.isfinite(d)]
                    se=np.sqrt((nblocks-1)/nblocks*np.sum((d-d.mean())**2)) if len(d)==nblocks and min_blocks>=8 else np.nan
                    c=float(student_t.ppf(.975,nblocks-1)) if nblocks>=8 else np.nan
                    row.update(delete_valid=len(d),delete_min=float(d.min()) if len(d) else np.nan,
                        delete_max=float(d.max()) if len(d) else np.nan,delete_se=se,
                        delete_lo=p[i,j]-c*se,delete_hi=p[i,j]+c*se)
                    positive=bool(row["block_lo"]>0 and row["two_way_lo"]>0 and len(d)==nblocks and (d>0).all())
                    negative=bool(row["block_hi"]<0 and row["two_way_hi"]<0 and len(d)==nblocks and (d<0).all())
                    row["robust_direction"]="positive" if positive else ("negative" if negative else "unresolved")
                    out["effects"].append(row)
        for r,state in enumerate(RANGES):
            mu,cov,total,xmean,ym=components[r]
            vals=[(COMP[i],cov[i,i]) for i in range(4)]
            vals += [(COMP[i]+"_x_"+COMP[j],2*cov[i,j]) for i in range(4) for j in range(i+1,4)]
            for name,var in vals+[("observed_total",total)]:
                for j,trait in enumerate(H.TRAITS+("joint_trace",)):
                    val=float(var[j] if j<3 else var.sum());den=float(total[j] if j<3 else total.sum())
                    out["decomposition"].append(dict(weight=weight,range_state=state,component=name,trait=trait,
                        variance=val,fraction=val/den if den>0 else np.nan))
        delta=components[1][0]-components[0][0]
        observed=components[1][4]-components[0][4]
        np.testing.assert_allclose(delta.sum(0),observed,atol=1e-10)
        for i,name in enumerate(COMP+("observed_total",)):
            for j,trait in enumerate(H.TRAITS):
                out["mean_difference"].append(dict(weight=weight,component=name,trait=trait,
                    difference=float(delta[i,j] if i<4 else observed[j])))
        xn,xi=[v[3] for v in components]
        bn,bi=[v[3][-6:] for v in fits]
        c1=(xi-xn)[:,None]*(bn+bi)/2
        c2=(xi+xn)[:,None]*(bi-bn)/2
        np.testing.assert_allclose(c1+c2,xi[:,None]*bi-xn[:,None]*bn,atol=1e-10)
        np.testing.assert_allclose((c1+c2)[:3].sum(0),delta[1],atol=1e-10)
        np.testing.assert_allclose((c1+c2)[3:].sum(0),delta[2],atol=1e-10)
        for i,axis in enumerate(AXES[:6]):
            for j,trait in enumerate(H.TRAITS):
                out["mean_split"].append(dict(weight=weight,axis=axis,trait=trait,
                    climate_composition=c1[i,j],coefficient_difference=c2[i,j],total=c1[i,j]+c2[i,j]))
    return out

def self_test():
    rng=np.random.default_rng(13);n=180
    x=rng.normal(size=(n,12));X=sparse.csr_matrix(x);y=rng.normal(size=(n,3));w=rng.uniform(.2,2,n)
    b,s,rel=fit(X,y,w,True)
    v=rng.normal(size=n);v-=w@v/w.sum()
    eps=1e-5
    plus,_=fit(X,y,w*(1+eps*v));minus,_=fit(X,y,w*(1-eps*v))
    np.testing.assert_allclose((plus-minus)/(2*eps),np.einsum("i,ijk->jk",v,s),atol=2e-8)
    vs,ns=uncertainty(s,np.arange(n)%12,np.array([str(k%40) for k in range(n)]))
    assert ns[0]==12 and ns[1]==40
    z=rng.normal(size=(n,H.P));z[:,-3:]=y
    X=sparse.csr_matrix(np.column_stack([x[:,:6],z[:,:6]]));b,s,rel=fit(X,y,w,True)
    mu,C,T,_,_=decompose(z,X,b,w)
    np.testing.assert_allclose(C.sum((0,1)),T)
    print("PASS exact penalized-score derivative, cluster aggregation and full variance/mean identities")

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--species",choices=("arvense","vulgare"));ap.add_argument("--reference",type=Path);ap.add_argument("--self-test",action="store_true");a=ap.parse_args()
    if a.self_test:self_test();return
    if not a.species or a.reference is None:ap.error("species and reference required")
    sp="Cirsium "+a.species
    ref=load_reference(a.reference,a.species)
    sn,si=B.load(sp);f=pd.concat([sn,si],ignore_index=True)
    assert (len(sn),len(si))==B.F.COUNTS[sp] and f.obs_id.is_unique
    x,m,ok,pos=clock.build_climate(f);assert ok.all()
    z=H.frame_values(f,x,m)
    X=M.design(f[["latitude","longitude"]].to_numpy(float),z)[-1]
    out=run(f,z,X,ref)
    OUT.mkdir(parents=True,exist_ok=False)
    for k,rows in out.items():
        tab=pd.DataFrame(rows);tab["species"]=sp
        assert not set(tab)&{"obs_id","user_id","latitude","longitude","block","cell","accepted_key"}
        tab.to_csv(OUT/(k+".csv"),index=False)
        if k=="effects":print(tab[["weight","scope","axis","trait","estimate","block_lo","block_hi","two_way_lo","two_way_hi","delete_min","delete_max","robust_direction"]].to_string(index=False),flush=True)
        if k in ("mean_difference","support","replay"):print(tab.to_string(index=False),flush=True)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",species=sp,counts=[len(sn),len(si)],
        original_artifact=ARTIFACTS[a.species][0],original_sha256=ARTIFACTS[a.species][1],
        aggregate_only=True,geographic_cell_aggregation=False,penalty=1,
        interval="conditional influence block/observer/two-way; paired block deletion sensitivity; no p-value family",
        interpretation="regularized cross-sectional associations and exact fitted component identities, not causal effects or observed evolution"),indent=2)+"\n")
if __name__=="__main__":main()
