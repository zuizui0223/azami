"""JTNM native hierarchy: exact probability decomposition, descriptive diagnostics."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
H=(.6,1.2)
TOL=1e-10

def soft(x,h):
    x=np.asarray(x,float)
    assert x.ndim==2 and np.isfinite(x).all()
    z=-.5*((x[:,:,None]-np.array([-1.5,0.,1.5]))/h)**2
    z-=z.max(axis=2,keepdims=True)
    q=np.maximum(np.exp(z),1e-12)
    q/=q.sum(axis=2,keepdims=True)
    a=q[:,0,:]
    for i in range(1,x.shape[1]):
        a=(a[:,:,None]*q[:,i,None,:]).reshape(len(x),-1)
    np.testing.assert_allclose(a.sum(1),1.,rtol=0,atol=TOL)
    return a

def joint(a,b):
    j=a.T@b/len(a)
    assert np.isfinite(j).all() and abs(j.sum()-1)<TOL
    return j

def independent(j):
    return np.outer(j.sum(1),j.sum(0))

def mi(j):
    k=j>0
    return float(np.sum(j[k]*np.log2(j[k]/independent(j)[k])))

def norm(a):
    return .5*float(np.abs(a).sum())

def trace(x):
    return float(np.mean(np.sum((x-x.mean(0))**2,axis=1)))

def cov(a,b):
    return (joint(a,b)-np.outer(a.mean(0),b.mean(0)))*len(a)/(len(a)-1)

def finite_depth(a,b,key):
    rng=np.random.default_rng(int.from_bytes(hashlib.sha256(str(key).encode()).digest()[:8],"big"))
    rows=[]
    for _ in range(32):
        ix=rng.choice(len(a),32,replace=False)
        i,j=ix[:16],ix[16:]
        c,d=cov(a[i],b[i]),cov(a[j],b[j])
        observed=(mi(joint(a[i],b[i]))+mi(joint(a[j],b[j])))/2
        permuted=(mi(joint(a[i],b[rng.permutation(i)]))+mi(joint(a[j],b[rng.permutation(j)])))/2
        rows.append((np.sum(c*d),observed,permuted))
    return np.mean(rows,axis=0)

def taxon_summary(a,b,geo):
    j=joint(a,b);m=independent(j)
    _,idx=np.unique(np.floor((geo+[90.,180.])/5).astype(int),axis=0,return_inverse=True)
    p=np.zeros_like(j);cmi=0.;singletons=0;small=0
    for g in np.unique(idx):
        mask=idx==g;n=int(mask.sum())
        u=joint(a[mask],b[mask])
        p+=n/len(a)*independent(u)
        cmi+=n/len(a)*mi(u)
        singletons+=int(n==1)
        small+=n*int(n<8)
    np.testing.assert_allclose(p.sum(0),j.sum(0),atol=TOL,rtol=0)
    np.testing.assert_allclose(p.sum(1),j.sum(1),atol=TOL,rtol=0)
    return j,m,p,cmi,int(idx.max()+1),singletons,small/len(a)

def components(j,m,g):
    z=independent(j)
    d1,d2,d3=j-g,g-m,m-z
    np.testing.assert_allclose(j-z,d1+d2+d3,atol=TOL,rtol=0)
    out=dict(pooled_MI_bits=mi(j),pooled_dependence_TV=norm(j-z),
        within_block_component_TV=norm(d1),between_block_within_taxon_component_TV=norm(d2),
        between_taxon_component_TV=norm(d3),within_taxon_net_component_TV=norm(j-m))
    out["component_cancellation_TV"]=norm(d1)+norm(d2)+norm(d3)-norm(j-z)
    assert out["component_cancellation_TV"]>=-TOL
    return out

def self_test():
    a=np.array([[.45,.05],[.05,.45]])
    b=np.array([[.05,.45],[.45,.05]])
    z=independent(a)
    np.testing.assert_allclose((a+b)/2,z,atol=TOL)
    assert mi(a)>0 and abs(mi(z))<TOL
    p=np.outer([.8,.2],[.8,.2]);q=np.outer([.2,.8],[.2,.8])
    j=(p+q)/2
    r=components(j,j,j)
    assert r["between_taxon_component_TV"]>0 and r["within_taxon_net_component_TV"]==0
    x=np.random.default_rng(15).normal(size=(1024,3))
    y=np.column_stack([x[:,0]**2,x[:,1],x[:,2],x[:,0],x[:,1]])
    aa,bb=soft(x,.6),soft(y,.6)
    f=finite_depth(aa,bb,"synthetic")
    np.testing.assert_array_equal(f,finite_depth(aa,bb,"synthetic"))
    assert f[0]>0 and f[1]>f[2]
    assert abs(mi(joint(np.tile(aa[:1],(len(bb),1)),bb)))<TOL
    g=np.column_stack([np.zeros(len(x)),x[:,0]*10])
    j,m,p,cmi,*_=taxon_summary(aa,bb,g)
    components(j,m,p)
    print("PASS native hierarchy telescoping, pure sorting, cancellation, soft dimensions, finite-depth deterministic signal",flush=True)

def execute(source,receipt,out):
    from analysis.v5 import part1_common_scale_bridge as B
    d,prov=B.load_source(source,receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    # Same ordering and equal-taxon standardization as frozen historical S1.
    taxa,mean,sd=B.prepare(d,"photo_equal")
    keys=sorted(d.accepted_key.unique())
    assert len(keys)==len(taxa)==242
    rows=[]
    for h in H:
        jj=[];mm=[];gg=[];stats=[];depth=[]
        for key,t in zip(keys,taxa):
            z=(t["z"]-mean)/sd
            x,y=z[:,5:],z[:,:5]
            a,b=soft(x,h),soft(y,h)
            j,m,p,cmi,blocks,singletons,small=taxon_summary(a,b,t["geo"])
            jj.append(j);mm.append(m);gg.append(p)
            stats.append((len(z),mi(j),cmi,trace(x),trace(y),blocks,singletons,small,norm(j-m),norm(j-p)))
            if len(z)>=32:
                depth.append(finite_depth(a,b,key))
        s=np.array(stats);f=np.array(depth)
        assert len(s)==242 and s[:,0].sum()==157822
        row=dict(bandwidth=h,taxa=len(s),records=int(s[:,0].sum()),eligible_depth32_taxa=len(f),
            mean_taxon_MI_bits=float(s[:,1].mean()),median_taxon_MI_bits=float(np.median(s[:,1])),
            mean_taxon_block_conditional_MI_bits=float(s[:,2].mean()),
            mean_ITV_trace=float(s[:,3].mean()),mean_climate_trace=float(s[:,4].mean()),
            blocks=int(s[:,5].sum()),singleton_blocks=int(s[:,6].sum()),
            mean_record_mass_in_blocks_lt8=float(s[:,7].mean()),
            mean_taxon_dependence_TV=float(s[:,8].mean()),
            mean_taxon_within_block_net_TV=float(s[:,9].mean()),
            depth32_crossproduct_mean=float(f[:,0].mean()),depth32_crossproduct_median=float(np.median(f[:,0])),
            depth32_crossproduct_positive_share=float(np.mean(f[:,0]>0)),
            depth32_MI_mean=float(f[:,1].mean()),depth32_permuted_MI_mean=float(f[:,2].mean()),
            depth32_MI_excess=float(np.mean(f[:,1]-f[:,2])))
        row.update(components(np.mean(jj,0),np.mean(mm,0),np.mean(gg,0)))
        rows.append(row)
        print("JTNM_NATIVE",json.dumps(row),flush=True)
    out.mkdir(parents=True,exist_ok=False)
    pd.DataFrame(rows).to_csv(out/"summary.csv",index=False)
    rec=dict(status="COMPLETE",source=prov,records=len(d),taxa=len(taxa),aggregate_only=True,
        bandwidths=list(H),landmarks=[-1.5,0.,1.5],depth=32,draws=32,block_degree=5,
        observer_independent=False,permutation_is_descriptive=True,no_pvalues=True,no_causal_inference=True)
    (out/"receipt.json").write_text(json.dumps(rec,indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--self-test",action="store_true")
    for k in ("source","receipt","out"):p.add_argument("--"+k,type=Path)
    a=p.parse_args()
    if a.self_test:self_test()
    else:execute(a.source,a.receipt,a.out)
