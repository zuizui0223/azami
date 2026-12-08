"""Continuous grid-free within-taxon spatial profiles.

Exact moments for small taxa; importance integration with every observation
as an anchor for large taxa. No geographic partitions or distance eligibility.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from analysis.v5 import part1_grid_free_all_eligible as G
from analysis.v5 import part1_common_scale_bridge as B
from analysis.v5.part1_all_eligible import trait_cohorts

BANDWIDTH=np.array([10.,50.,100.,250.,500.,1000.,2500.])
RADIUS=6371.0088
EXACT_MAX=256
KNN=32
HALF_UNIFORM=8
HALF_NEAR=8

def neighbours(points,k):
    _,cand=cKDTree(points).query(points,k=k+1,workers=1)
    ids=np.arange(len(points))
    # Self need not occur first when coordinates are repeated.
    a=np.stack([r[r!=i][:k] for i,r in enumerate(cand)])
    assert a.shape==(len(points),k) and np.all(a!=ids[:,None])
    return a

def pair_batches(n,nn,rng,chunk=128):
    """Ordered distinct records, every anchor; weights for target probability."""
    for start in range(0,n,chunk):
        i=np.arange(start,min(n,start+chunk))
        if nn is None:
            a=np.repeat(i,n);b=np.tile(np.arange(n),len(i))
            keep=a!=b
            yield a[keep],b[keep],np.full(keep.sum(),1/(n*(n-1)))
        else:
            k=nn.shape[1];m=HALF_UNIFORM+HALF_NEAR
            u=rng.integers(n-1,size=(len(i),HALF_UNIFORM))
            u+=u>=i[:,None]
            r=rng.integers(k,size=(len(i),HALF_NEAR))
            close=np.take_along_axis(nn[i],r,axis=1)
            member=(u[:,:,None]==nn[i,None,:]).any(2)
            member=np.column_stack([member,np.ones(close.shape,bool)])
            # target / mixture: q(j|i)=.5/(n-1)+.5/k*I(j in nn_i)
            weight=1/(.5+.5*(n-1)/k*member)
            yield np.repeat(i,m),np.column_stack([u,close]).ravel(),weight.ravel()/(n*m)

def features(delta):
    x=delta[:,:5];y=delta[:,5:]
    return np.column_stack([np.ones(len(delta)),(x[:,:,None]*x[:,None,:]).reshape(len(delta),25),
        (x[:,:,None]*y[:,None,:]).reshape(len(delta),5*y.shape[1]),y*y])

def exact_reference(t):
    z=t["z"];n=len(z);k=z.shape[1]-5
    v=2*B.cov(z,np.full(n,1/n))*n/(n-1)
    return np.r_[1.,v[:5,:5].ravel(),v[:5,5:].ravel(),np.diag(v)[5:]]

def integrate(t,seed):
    z=t["z"];p=B.xyz(t["geo"]);n=len(z)
    if n<2:return None
    nn=None if n<=EXACT_MAX else neighbours(p,KNN)
    k=z.shape[1]-5;width=1+25+5*k+k
    out=[];draw_counts=[]
    for half in range(1 if nn is None else 2):
        acc=np.zeros((1+2*len(BANDWIDTH),width));draws=0
        for a,b,w in pair_batches(n,nn,np.random.default_rng(seed+half)):
            d=z[a]-z[b]
            chord2=np.sum((p[a]-p[b])**2,axis=1)*RADIUS**2
            u=chord2[None,:]/(2*BANDWIDTH[:,None]**2)
            near=np.exp(-u);far=-np.expm1(-u)
            weights=np.vstack([np.ones(len(a)),near,far])*w[None,:]
            acc+=weights@features(d);draws+=len(a)
        np.testing.assert_allclose(acc[1:1+len(BANDWIDTH)]+acc[1+len(BANDWIDTH):],
            np.broadcast_to(acc[0],(len(BANDWIDTH),width)),rtol=1e-8,atol=1e-9)
        out.append(acc);draw_counts.append(draws)
    if nn is None:
        np.testing.assert_allclose(out[0][0],exact_reference(t),rtol=1e-8,atol=1e-9)
        out=out*2
    return dict(half=np.stack(out),exact=exact_reference(t),n=n,
        method="exact" if nn is None else "importance",pair_evaluations=sum(draw_counts))

def unpack(M,k):
    return M[...,0],M[...,1:26].reshape(M.shape[:-1]+(5,5)),M[...,26:26+5*k].reshape(M.shape[:-1]+(5,k)),M[...,-k:]

def summary(taxa,traits,cohort,seed):
    results=[];n_singletons=0
    for i,t in enumerate(taxa):
        q=integrate(t,seed+3*i)
        if q is None:n_singletons+=1
        else:results.append(q)
        if (i+1)%50==0:print("PASS integrated anchors",cohort,i+1,flush=True)
    n=len(results);k=len(traits)
    H=np.stack([q["half"] for q in results]) # taxon, half, kernel, feature
    X=np.stack([q["exact"] for q in results])
    M=H.mean(1)
    W=G.normalize(G.counts(n,seed+1_000_000))
    _,_,_,whole_y=unpack(X,k)
    T=G.maps(traits)[1][5:5+k,:]
    base=whole_y@T;good=base>1e-12
    ends=G.endpoints(traits)
    support=[];slopes=[];distances=[];contrasts=[]
    labels=[("whole_range_exact",0.)]+[("smooth_near",h) for h in BANDWIDTH]+[("complement",h) for h in BANDWIDTH]
    fit_cache={}
    def pooled(q,boot):
        return boot@q
    for j,(mode,h) in enumerate(labels):
        q=X if j==0 else M[:,j]
        h1=X if j==0 else H[:,0,j]
        h2=X if j==0 else H[:,1,j]
        mass,A,C,dy=unpack(pooled(q,W),k)
        # Same mass for XX and XY, so no conditional normalization needed to fit.
        b=G.fit(A,C)
        fit_cache[j]=b
        def calc_half(a):
            m,xx,xy,y=unpack(pooled(a,W[:1]),k)
            return G.fit(xx,xy)[0],np.divide((y@T)[0],m[0],out=np.full(len(ends),np.nan),where=m[0]>0)
        b1,y1=calc_half(h1);b2,y2=calc_half(h2)
        raw_mass=q[:,0];point_mass=raw_mass.mean()
        eff=raw_mass.sum()**2/(raw_mass@raw_mass) if raw_mass@raw_mass>0 else 0.
        support.append(dict(cohort=cohort,kernel=mode,bandwidth_km=h,all_taxa=len(taxa),
            pair_taxa=n,records=sum(t["n"] for t in taxa),records_in_pair_taxa=sum(r["n"] for r in results),
            taxa_positive_kernel_mass=int((raw_mass>0).sum()),effective_taxa=eff,**G.report(mass)))
        for i,axis in enumerate(B.AXES):
            for t,tr in enumerate(traits):
                slopes.append(dict(cohort=cohort,kernel=mode,bandwidth_km=h,axis=axis,trait=tr,
                    half1=b1[i,t],half2=b2[i,t],**G.report(b[:,i,t])))
        dy_end=dy@T
        _,_,_,per_taxon=unpack(q,k)
        yy=per_taxon@T
        for t,tr in enumerate(ends):
            vals=np.divide(dy_end[:,t],mass,out=np.full(len(W),np.nan),where=mass>1e-14)
            distances.append(dict(cohort=cohort,kernel=mode,bandwidth_km=h,trait=tr,metric="squared_distance",
                half1=y1[t],half2=y2[t],**G.report(vals)))
            den=W@(raw_mass*good[:,t])
            per=np.divide(yy[:,t],base[:,t],out=np.zeros(n),where=good[:,t])
            ratio=np.divide(W@per,den,out=np.full(len(W),np.nan),where=den>1e-14)
            def half_ratio(a):
                _,_,_,v=unpack(a,k)
                val=(v@T)[:,t]
                numer=np.divide(val,base[:,t],out=np.zeros(n),where=good[:,t]).sum()
                denom=np.sum(a[:,0]*good[:,t])
                return numer/denom if denom>1e-14 else np.nan
            distances.append(dict(cohort=cohort,kernel=mode,bandwidth_km=h,trait=tr,metric="ratio_to_taxon_whole_range",
                half1=half_ratio(h1),half2=half_ratio(h2),**G.report(ratio)))
    for j,h in enumerate(BANDWIDTH,start=1):
        v=fit_cache[j]-fit_cache[j+len(BANDWIDTH)]
        for i,axis in enumerate(B.AXES):
            for t,tr in enumerate(traits):
                contrasts.append(dict(cohort=cohort,bandwidth_km=h,axis=axis,trait=tr,
                    comparison="smooth_near_minus_complement",**G.report(v[:,i,t])))
    # The known exact full-pair moments provide a check on numerical integration,
    # not an ecological result or a new test.
    truth=X.mean(0)
    check=[]
    for label,q in (("half1",H[:,0,0]),("half2",H[:,1,0]),("combined",M[:,0])):
        avg=q.mean(0)
        error=np.linalg.norm(avg[1:]-truth[1:])/max(np.linalg.norm(truth[1:]),1e-12)
        check.append(dict(cohort=cohort,replicate=label,exact_taxa=sum(r["method"]=="exact" for r in results),
            importance_taxa=sum(r["method"]=="importance" for r in results),singleton_taxa=n_singletons,
            records=sum(r["n"] for r in results),pair_evaluations=sum(r["pair_evaluations"] for r in results),
            reference_mass=avg[0],relative_moment_error=error))
    return support,slopes,distances,contrasts,check

def main():
    p=argparse.ArgumentParser()
    for name in ("source","receipt","out"):p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args();d,prov=B.load_source(a.source,a.receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    _,mean,sd=B.prepare(d,"photo_equal")
    single,cov=trait_cohorts(a.source)
    assert [(len(single[t]),single[t].accepted_key.nunique()) for t in G.TRAITS]==[(170066,244),(186439,244),(176048,243)]
    U=[];S=[];D=[];C=[];E=[]
    for i,(name,df) in enumerate((("joint",d),*single.items())):
        taxa,traits=G.prepare(df,name,mean,sd)
        u,s,v,c,e=summary(taxa,traits,name,20261208+100_000*i)
        U+=u;S+=s;D+=v;C+=c;E+=e
        print("PASS grid-free smooth profiles",name,len(taxa),len(df),flush=True)
    frames={"kernel_support":pd.DataFrame(U),"signed":pd.DataFrame(S),"distance":pd.DataFrame(D),
            "paired_scale_contrast":pd.DataFrame(C),"integration_check":pd.DataFrame(E)}
    a.out.mkdir(parents=True,exist_ok=True)
    for name,f in frames.items():
        assert not set(f)&{"accepted_key","taxon_name","obs_id","latitude","longitude","keys"}
        f.to_csv(a.out/(name+".csv"),index=False)
        if name in ("signed","paired_scale_contrast","distance","kernel_support"):f=f[f.cohort.eq("joint")]
        print(name.upper()+"_BEGIN\n"+f.to_csv(index=False,float_format="%.10g")+name.upper()+"_END",flush=True)
    receipt=dict(status="grid_free_continuous_scale",source=prov,bandwidths_km=BANDWIDTH.tolist(),
        kernel="exp(-chord_km_squared/(2*h_squared)); complement 1-K; no hard spatial membership",
        exact_max_records=EXACT_MAX,nearest_proposal=KNN,uniform_partners_per_anchor_half=HALF_UNIFORM,
        nearest_partners_per_anchor_half=HALF_NEAR,every_record_anchor=True,bootstrap=G.BOOT,descriptive_only=True,
        no_geographic_cells=True,no_raw_exports=True)
    (a.out/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print("PASS grid-free continuous spatial profile",flush=True)
if __name__=="__main__":main()
