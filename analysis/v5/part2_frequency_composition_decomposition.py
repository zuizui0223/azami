"""Full-range two-reference decomposition of observed phenotype frequency differences.
No core95 outcome selection, no source ancestry inference, aggregate-only outputs.
"""
import argparse,json
from itertools import product
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from analysis.v5 import part2_native_repertoire_breadth as B
from analysis.v5 import part2_climate_blind_spatial_atlas as A
from analysis.v5 import phenotype_probability_field as W
from analysis.v5 import part2_natural_control_audit as C
from analysis.v5.part2_redistribution_mechanism_audit import exposure,EXPOSURES
from analysis.v5.part2_signed_reassembly_repeatability import bins,MARG

R,E=B.R,B.E
OUT=B.ROOT/"part2_frequency_composition_decomposition"
SEED=20261210
BOOT=399
CAL=float(C.A.CALIPER)
MAX_AXIS=float(C.A.MAX_AXIS)
MIN_DONORS=20
MIN_CELLS=3
MIN_USERS=8
MIN_TARGET=20
MODES=("constant","annual","monthly","joint","calendar")
REFS=("native","introduced","symmetric")
RANGES=("native","introduced")
TRAITS=("angle","chroma","outline")
EVENTS=tuple(t+"_"+k for t in TRAITS for k in ("low","middle","high"))
ENDS=tuple("joint_"+"_".join(x) for x in product(("low","middle","high"),repeat=3))+EVENTS+tuple("mean_"+t for t in TRAITS)
SCORES=("joint_brier","marginal_brier")+EVENTS
COMPONENTS=("full_paired","common","support_difference","composition","residual_difference","native_residual","introduced_residual")
CONTRASTS=((0,1),(0,2),(0,3),(0,4),(4,2),(1,3))
SCORE_MODELS=MODES+tuple(MODES[i]+"_minus_"+MODES[j] for i,j in CONTRASTS)

def weights_by_block(f,idx,bl,cell,user):
    if not len(idx):return np.empty(0)
    dest=f.tdwg1.astype(str).to_numpy()
    wt=np.zeros(len(idx))
    nb=len(np.unique(bl[idx]))
    for b in np.unique(bl[idx]):
        ib=np.flatnonzero(bl[idx]==b)
        for d in np.unique(dest[idx[ib]]):
            jj=ib[dest[idx[ib]]==d]
            ii=idx[jj]
            wt[jj]=A.localweights(cell[ii],user[ii])/(nb*len(np.unique(dest[idx[ib]])))
    np.testing.assert_allclose(wt.sum(),1,atol=1e-10)
    return wt

def weighted_scale(a,w):
    q=w/w.sum()
    mu=q@a;sd=np.sqrt(q@((a-mu)**2))
    assert np.isfinite(sd).all() and (sd>1e-8).all()
    return mu,sd

def reference_prediction(xn,xm,phase,mat,cell,user,w,tn,tm,tp,mode):
    n=len(tn);p=mat.shape[1]
    out=np.full((n,p),np.nan)
    ok=np.zeros(n,bool);counts=np.zeros(n,int)
    if mode=="constant":
        if len(mat)>=MIN_DONORS and len(np.unique(cell))>=MIN_CELLS and len(np.unique(user))>=MIN_USERS:
            out[:]=w@mat/w.sum();ok[:]=True;counts[:]=len(mat)
        return out,ok,counts
    if not len(mat):return out,ok,counts
    if mode=="calendar":
        u,inv=np.unique(tp,return_inverse=True)
        def candidates(i,q):
            return np.flatnonzero(np.abs((phase-int(q)+6)%12-6)<=1)
        qry=u
    else:
        if mode=="annual":
            src=xn/np.sqrt(xn.shape[1]);tar=tn/np.sqrt(tn.shape[1]);radius=CAL
        elif mode=="monthly":
            src=xm/np.sqrt(xm.shape[1]);tar=tm/np.sqrt(tm.shape[1]);radius=CAL
        elif mode=="joint":
            src=np.column_stack((xn/np.sqrt(xn.shape[1]),xm/np.sqrt(xm.shape[1])))
            tar=np.column_stack((tn/np.sqrt(tn.shape[1]),tm/np.sqrt(tm.shape[1])))
            radius=CAL*np.sqrt(2)
        else:raise ValueError(mode)
        qry,inv=np.unique(tar,axis=0,return_inverse=True)
        tree=cKDTree(src)
    # Query in bounded batches; no raw neighborhood or target values exported.
    vals=np.full((len(qry),p),np.nan);valid=np.zeros(len(qry),bool);nc=np.zeros(len(qry),int)
    for start in range(0,len(qry),64):
        end=min(start+64,len(qry))
        if mode=="calendar":
            near=[candidates(i,qry[i]) for i in range(start,end)]
        else:near=tree.query_ball_point(qry[start:end],radius+1e-10)
        for k,idx0 in enumerate(near,start):
            ix=np.asarray(idx0,dtype=int)
            if len(ix)<MIN_DONORS:continue
            if mode in ("annual","joint"):
                dx=xn[ix]-qry[k,:xn.shape[1]]*np.sqrt(xn.shape[1])
                keep=(np.sqrt(np.mean(dx*dx,axis=1))<=CAL+1e-10)&(np.max(np.abs(dx),axis=1)<=MAX_AXIS+1e-10)
                ix=ix[keep]
            if mode in ("monthly","joint"):
                q=qry[k] if mode=="monthly" else qry[k,xn.shape[1]:]
                dx=xm[ix]-q*np.sqrt(xm.shape[1])
                keep=(np.sqrt(np.mean(dx*dx,axis=1))<=CAL+1e-10)&(np.max(np.abs(dx),axis=1)<=MAX_AXIS+1e-10)
                ix=ix[keep]
            if len(ix)<MIN_DONORS or len(np.unique(cell[ix]))<MIN_CELLS or len(np.unique(user[ix]))<MIN_USERS:continue
            ww=w[ix];ww=ww/ww.sum()
            vals[k]=ww@mat[ix];valid[k]=True;nc[k]=len(ix)
    out=vals[inv];ok=valid[inv];counts=nc[inv]
    if ok.any():
        np.testing.assert_allclose(out[ok,:27].sum(1),1,atol=1e-10)
        np.testing.assert_allclose(out[ok,:27]@MARG,out[ok,27:36],atol=1e-10)
    return out,ok,counts

def brier(pred,obs):
    # The full empirical joint probability vector and its exact marginals.
    a=(pred[...,27:36]-obs[...,27:36])**2
    return np.concatenate([((pred[...,:27]-obs[...,:27])**2).sum(-1,keepdims=True),
                           a.mean(-1,keepdims=True),a],axis=-1)

def build(sp,f,annual,monthly,phase,mat):
    rg=(f.range_state.to_numpy()=="introduced").astype(int)
    geo=f[["latitude","longitude"]].to_numpy(float)
    bl=R.block(f);folds=W.folds(geo)
    u=f.user_id.astype(str).to_numpy();h=E.obs_fold(u)
    cell=A.cellid(f.latitude,f.longitude,1)
    dest=f.tdwg1.astype(str).to_numpy()
    rows=[];coverage=[];splits=[]
    for k in range(W.NFOLD):
        for half in (0,1):
            key=(k,half)
            train=np.flatnonzero((folds!=k)&(h!=half))
            test=np.flatnonzero((folds==k)&(h==half))
            assert not set(bl[train])&set(bl[test])
            assert not set(u[train])&set(u[test])
            nt=train[rg[train]==0]
            assert len(nt)>=MIN_DONORS and len(set(u[nt]))>=MIN_USERS
            wt=A.localweights(cell[nt],u[nt])
            am,asd=weighted_scale(annual[nt],wt);mm,msd=weighted_scale(monthly[nt],wt)
            xa=(annual-am)/asd;xm=(monthly-mm)/msd
            pred=np.full((len(test),2,len(MODES),len(ENDS)),np.nan)
            ok=np.zeros((len(test),2,len(MODES)),bool)
            donor_counts=np.zeros_like(ok,dtype=int)
            for r in (0,1):
                tr=train[rg[train]==r]
                assert len(tr)>=MIN_DONORS
                w=A.localweights(cell[tr],u[tr])
                for m,mode in enumerate(MODES):
                    p,a,n=reference_prediction(xa[tr],xm[tr],phase[tr],mat[tr],cell[tr],u[tr],w,
                                               xa[test],xm[test],phase[test],mode)
                    pred[:,r,m]=p;ok[:,r,m]=a;donor_counts[:,r,m]=n
                assert np.all(~ok[:,r,3]|(ok[:,r,1]&ok[:,r,2]))
            common=ok.all((1,2))
            pairs_ok=all((common&(rg[test]==r)).sum()>=MIN_TARGET and
                         len(np.unique(u[test][common&(rg[test]==r)]))>=MIN_USERS for r in (0,1))
            full_ok=all((rg[test]==r).any() for r in (0,1))
            splits.append(dict(fold=k,half=half,paired_full=bool(full_ok),paired_common=bool(pairs_ok)))
            for r in (0,1):
                loc=np.flatnonzero(rg[test]==r);ix=test[loc]
                if not len(ix):continue
                wt=weights_by_block(f,ix,bl,cell,u)
                cm=common[loc]
                assert len(wt)==len(ix)
                for d in np.unique(dest[ix]):
                    ss=dest[ix]==d;jj=loc[ss]
                    a=dict(fold=k,half=half,range_state=RANGES[r],TDWG1=d,
                           records=int(ss.sum()),observers=len(np.unique(u[ix[ss]])),
                           common_records=int(common[jj].sum()),common_observers=len(np.unique(u[test[jj][common[jj]]])),
                           base_mass=float(wt[ss].sum()),common_mass=float(wt[ss&cm].sum()),
                           common_blocks=len(np.unique(bl[ix[ss&cm]])),paired_common=bool(pairs_ok))
                    for m,mode in enumerate(MODES):
                        for rr,name in enumerate(RANGES):
                            a[mode+"_support_"+name]=int(ok[jj,rr,m].sum())
                        a[mode+"_support_both"]=int(ok[jj,:,m].all(1).sum())
                    coverage.append(a)
                for b in np.unique(bl[ix]):
                    ll=np.flatnonzero(bl[ix]==b)
                    gi=ix[ll];cw=wt[ll]
                    use=ll[cm[ll]]
                    gi2=ix[use];sw=wt[use]
                    full=cw@mat[gi]
                    s=np.zeros((1+2*len(MODES),len(ENDS)))
                    l=np.zeros((2,len(MODES),len(SCORES)))
                    if len(use):
                        v=pred[loc[use]]
                        assert np.isfinite(v).all()
                        obs=mat[gi2]
                        s[0]=sw@obs
                        s[1:]=np.einsum("i,irmq->rmq",sw,v).reshape(-1,len(ENDS))
                        lloss=brier(v,obs[:,None,None,:])
                        l=np.einsum("i,irmq->rmq",sw,lloss)
                    rows.append(dict(key=key,r=r,b=int(b),full_mass=float(cw.sum()),common_mass=float(sw.sum()),
                         full=full,common=s,loss=l,records=len(gi),common_records=len(gi2),paired_common=pairs_ok))
            print(sp,"fold",k,"half",half,"targets",len(test),"common",int(common.sum()),"paired",pairs_ok,flush=True)
    return rows,coverage,splits

def calculate(rows,keys,w,ids,common=True):
    if not keys:return None
    f=[];s=[];l=[]
    for key in keys:
        ff=[];ss=[];ll=[]
        for r in (0,1):
            q=[v for v in rows if v["key"]==key and v["r"]==r]
            a=np.array([w[np.searchsorted(ids,v["b"])] for v in q])
            fm=np.array([v["full_mass"] for v in q])
            sm=np.array([v["common_mass"] for v in q])
            if a@fm<=0 or (common and a@sm<=0):return None
            ff.append(np.einsum("i,iq->q",a,np.stack([v["full"] for v in q]))/(a@fm))
            if common:
                ss.append(np.einsum("i,ijq->jq",a,np.stack([v["common"] for v in q]))/(a@sm))
                ll.append(np.einsum("i,irmq->rmq",a,np.stack([v["loss"] for v in q]))/(a@sm))
        f.append(ff)
        if common:s.append(ss);l.append(ll)
    return np.mean(f,axis=0),np.mean(s,axis=0) if common else None,np.mean(l,axis=0) if common else None

def components(f,s):
    obs=s[:,0]
    pred=s[:,1:].reshape(2,2,len(MODES),len(ENDS))
    obs_delta=obs[1]-obs[0];full_delta=f[1]-f[0]
    env=pred[1]-pred[0]
    r0=obs[0]-pred[0];r1=obs[1]-pred[1]
    rr=r1-r0
    ans=np.zeros((3,len(MODES),len(COMPONENTS),len(ENDS)))
    for r in (0,1):
        for m in range(len(MODES)):
            ans[r,m]=np.stack([full_delta,obs_delta,full_delta-obs_delta,env[r,m],rr[r,m],r0[r,m],r1[r,m]])
    ans[2]=(ans[0]+ans[1])/2
    np.testing.assert_allclose(ans[:,:,1],ans[:,:,3]+ans[:,:,4],atol=1e-10)
    np.testing.assert_allclose(ans[:,:,0],ans[:,:,2]+ans[:,:,3]+ans[:,:,4],atol=1e-10)
    np.testing.assert_allclose(ans[:,:,4],ans[:,:,6]-ans[:,:,5],atol=1e-10)
    np.testing.assert_allclose(ans[:,0,3],0,atol=1e-10)
    np.testing.assert_allclose(ans[...,:27].sum(-1),0,atol=1e-10)
    np.testing.assert_allclose(ans[...,:27]@MARG,ans[...,27:36],atol=1e-10)
    return ans

def score_contrasts(l):
    return np.concatenate([l,np.stack([l[:,:,i]-l[:,:,j] for i,j in CONTRASTS],axis=2)],axis=2)

def summarize(sp,rows,splits):
    ids=np.array(sorted(set(r["b"] for r in rows)),int)
    all_keys=[(r["fold"],r["half"]) for r in splits if r["paired_full"]]
    keys=[(r["fold"],r["half"]) for r in splits if r["paired_common"]]
    full=calculate(rows,all_keys,np.ones(len(ids)),ids,common=False)
    support=[]
    for r in (0,1):
        a=[v for v in rows if v["r"]==r]
        q=[v for v in a if v["key"] in keys and v["common_mass"]>0]
        support.append(dict(range_state=RANGES[r],all_records=sum(v["records"] for v in a),
            all_common_records=sum(v["common_records"] for v in a),paired_common_records=sum(v["common_records"] for v in q),
            paired_full_records=sum(v["records"] for v in a if v["key"] in keys),
            paired_common_blocks=len(set(v["b"] for v in q)),paired_common_splits=len(keys),paired_full_splits=len(all_keys)))
    frow=[]
    if full is not None:
        f=full[0]
        for k,e in enumerate(ENDS):frow.append(dict(endpoint=e,native=f[0,k],introduced=f[1,k],delta=f[1,k]-f[0,k],paired_full_splits=len(all_keys)))
    shape=(3,len(MODES),len(COMPONENTS),len(ENDS));sshape=(2,2,len(SCORE_MODELS),len(SCORES))
    point=np.full(shape,np.nan);low=point.copy();high=point.copy()
    sc=np.full(sshape,np.nan);slo=sc.copy();shi=sc.copy()
    status="insufficient_support";valid=0
    if keys:
        ans=calculate(rows,keys,np.ones(len(ids)),ids)
        assert ans is not None
        point=components(ans[0],ans[1]);sc=score_contrasts(ans[2])
        status="descriptive_only"
        if len(keys)==6 and min(v["paired_common_blocks"] for v in support)>=8:
            rng=np.random.default_rng(SEED)
            draws=rng.multinomial(len(ids),np.ones(len(ids))/len(ids),size=BOOT)
            bs=[];bl=[]
            for w in draws:
                a=calculate(rows,keys,w,ids)
                if a is None:continue
                bs.append(components(a[0],a[1]));bl.append(score_contrasts(a[2]))
            valid=len(bs)
            if valid>=.95*BOOT:
                low,high=np.quantile(bs,[.025,.975],axis=0)
                slo,shi=np.quantile(bl,[.025,.975],axis=0)
                status="conditional_pointwise"
    commonmeta=dict(status=status,valid_bootstrap=valid,paired_splits=len(keys))
    decomp=[];scores=[]
    for i,ref in enumerate(REFS):
        for j,m in enumerate(MODES):
            for k,name in enumerate(COMPONENTS):
                for q,e in enumerate(ENDS):
                    decomp.append(dict(reference=ref,model=m,component=name,endpoint=e,estimate=point[i,j,k,q],
                         lo=low[i,j,k,q],hi=high[i,j,k,q],**commonmeta))
    for r,rg in enumerate(RANGES):
        for i,ref in enumerate(RANGES):
            for j,m in enumerate(SCORE_MODELS):
                for k,e in enumerate(SCORES):
                    scores.append(dict(target_range=rg,reference=ref,model_or_contrast=m,metric=e,estimate=sc[r,i,j,k],
                         lo=slo[r,i,j,k],hi=shi[r,i,j,k],**commonmeta))
    return decomp,scores,support,frow

def self_test():
    rng=np.random.default_rng(9)
    x=np.repeat(np.array([[0.,0.],[0.02,0.02],[0.04,0.04]]),10,axis=0)
    z=rng.normal(size=(30,3));j=bins(z,np.array([[-.5]*3,[.5]*3]));mat=np.column_stack([j,j@MARG,z])
    cells=np.repeat(np.arange(3),10);u=np.array([str(k) for k in range(30)]);w=np.ones(30)/30
    phase=np.zeros(30,int);tn=np.array([[0.,0.],[100.,100.]]);tm=np.array([[0.,0.],[0.,0.]])
    pp,ok,c=reference_prediction(x,x,phase,mat,cells,u,w,tn,tm,np.array([0,6]),"joint")
    assert ok.tolist()==[True,False] and c.tolist()==[30,0]
    np.testing.assert_allclose(pp[0],mat.mean(0),atol=1e-10)
    p,ok,_=reference_prediction(x,x,phase,mat,cells,u,w,tn,tm,np.array([0,6]),"calendar")
    assert ok.tolist()==[True,False]
    # Construct probability-valued reference profiles and test exact decomposition.
    f=np.stack([mat[:15].mean(0),mat[15:].mean(0)])
    a=np.zeros((2,1+2*len(MODES),len(ENDS)));a[:,0]=f
    for r in (0,1):
        for k in range(len(MODES)):
            a[r,1:][k]=f[0] if k==0 else f[r]
            a[r,1:][len(MODES)+k]=f[1] if k==0 else f[r]
    p=components(f,a)
    np.testing.assert_allclose(p[:,0,3],0,atol=1e-10)
    np.testing.assert_allclose(p[:,1:,4],0,atol=1e-10)
    assert brier(mat[:5],mat[:5]).max()==0
    print("PASS donor support, calendar wrap, mass, exact two-reference decomposition and scores",flush=True)

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--species",choices=("arvense","vulgare"));ap.add_argument("--self-test",action="store_true")
    a=ap.parse_args()
    if a.self_test:self_test();return
    if not a.species:ap.error("--species required")
    sp="Cirsium "+a.species
    sn,si=B.load(sp);f=pd.concat([sn,si],ignore_index=True)
    annual=f[B.CLIMATE].to_numpy(float);monthly,date=exposure(f)
    assert np.isfinite(annual).all() and np.isfinite(monthly).all() and date.notna().all(),"EXPOSURE_COHORT_CHANGED"
    phase=(date.dt.month.to_numpy(int)-1+6*(f.latitude.to_numpy()<0))%12
    z=f[B.TRAITS].to_numpy(float)
    mu=z[:len(sn)].mean(0);sd=z[:len(sn)].std(0);assert (sd>0).all()
    z=(z-mu)/sd
    cut=np.quantile(z[:len(sn)],[.2,.8],axis=0)
    j=bins(z,cut);mat=np.column_stack([j,j@MARG,z])
    rows,coverage,splits=build(sp,f,annual,monthly,phase,mat)
    decomp,scores,support,full=summarize(sp,rows,splits)
    OUT.mkdir(parents=True,exist_ok=True)
    for name,items in (("decomposition",decomp),("scores",scores),("coverage",coverage),("paired_splits",splits),("support",support),("full_observed",full)):
        df=pd.DataFrame(items);df["species"]=sp
        assert not set(df)&{"obs_id","user_id","latitude","longitude","block","observer","cell"}
        df.to_csv(OUT/(name+".csv"),index=False)
        if name in ("support","paired_splits"):print(name+"\n"+df.to_string(index=False),flush=True)
        if name=="decomposition":print(df[(df.reference=="symmetric")&(df.endpoint=="chroma_low")].to_string(index=False),flush=True)
        if name=="scores":print(df[(df.metric=="joint_brier")&df.model_or_contrast.str.contains("_minus_")].to_string(index=False),flush=True)
    (OUT/"receipt.json").write_text(json.dumps(dict(status="COMPLETE",species=sp,native=len(sn),introduced=len(si),
        trait_order=B.TRAITS,annual_axes=B.CLIMATE,monthly_axes=EXPOSURES,caliper=CAL,max_axis=MAX_AXIS,
        min_donor_records=MIN_DONORS,min_donor_cells=MIN_CELLS,min_donor_observers=MIN_USERS,
        models=MODES,reference_domains=RANGES,paired_fold_halves=6,bootstrap=BOOT,aggregate_only=True,climate_core_filter=False,
        limitation="descriptive cross-fitted common-support decomposition; reference error and seasonal photo process unresolved; no causal mechanism"),indent=2)+"\n")
if __name__=="__main__":main()
