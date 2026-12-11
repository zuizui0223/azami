"""JTNM S1: within-taxon niche organization on an already authorized source.
No source restoration or record-level output. See frozen design in docs/.
"""
import argparse
import hashlib
import itertools
import json
from pathlib import Path
import numpy as np
import pandas as pd

H=(.6,1.2)
DEPTH=32
DRAWS=32
MIN_RECORDS=40
TOL=1e-9
REPS=('global','relative_traits','relative_both')
METRICS=('ITV','breadth','within','between','between_fraction','null_fraction',
         'excess_fraction','niche_TV','MI_bits','permuted_TV','TV_excess','split_crossproduct')


def soft(x,h):
    x=np.asarray(x,float)
    z=-.5*((x[:,:,None]-np.array([-1.5,0.,1.5]))/h)**2
    z-=z.max(2,keepdims=True)
    a=np.maximum(np.exp(z),1e-12)
    a/=a.sum(2,keepdims=True)
    out=a[:,0,:]
    for k in range(1,x.shape[1]):
        out=(out[:,:,None]*a[:,k,None,:]).reshape(len(x),-1)
    np.testing.assert_allclose(out.sum(1),1.,rtol=0,atol=TOL)
    return out


def relative(t):
    z=t-t.mean(0);s=np.sqrt((z*z).mean(0));good=s>1e-10
    return np.divide(z,s,out=np.zeros_like(z),where=good),int((~good).sum())


def trace(x):
    return float(np.sum((x-x.mean(0))**2)/len(x))


def joint(a,b):
    return a.T@b/len(a)


def tv(j):
    return float(.5*np.abs(j-np.outer(j.sum(1),j.sum(0))).sum())


def mi(j):
    p=np.outer(j.sum(1),j.sum(0));ok=j>0
    return float(np.sum(j[ok]*np.log2(j[ok]/p[ok])))


def cov(a,b):
    n=len(a);assert n>1
    return n/(n-1)*(joint(a,b)-np.outer(a.mean(0),b.mean(0)))


def metrics(t,e,a,b):
    n=len(t);assert n==len(e)==len(a)==len(b)
    ec=e-e.mean(0);p=a.mean(0);k=p>0
    mu=(a[:,k].T@ec)/(n*p[k,None])
    B=trace(e);P=float(np.sum(p[k,None]*mu**2));W=B-P
    assert W>=-TOL*max(1.,B)
    # Independent conditional variance calculation, not just subtraction.
    second=a[:,k].T@np.sum(ec**2,axis=1)/n
    np.testing.assert_allclose(W,np.sum(second-p[k]*np.sum(mu**2,axis=1)),rtol=TOL,atol=TOL)
    j=joint(a,b);v=tv(j);info=mi(j)
    assert info>=-TOL and v<=np.sqrt(max(info,0.)*np.log(2)/2)+TOL
    valid=n>1 and B>1e-12
    frac=P/B if valid else np.nan
    null=((np.sum((a[:,k]**2).sum(0)/(n*p[k]))-1)/(n-1)) if valid else np.nan
    assert not valid or (-TOL<=null<=1+TOL and -TOL<=frac<=1+TOL)
    return dict(ITV=trace(t),breadth=B,within=max(0.,W),between=P,
        between_fraction=frac,null_fraction=null,excess_fraction=frac-null,
        niche_TV=v if valid else np.nan,MI_bits=max(0.,info) if valid else np.nan,
        permuted_TV=np.nan,TV_excess=np.nan,split_crossproduct=np.nan)


def depth_indices(n,key):
    seed=int.from_bytes(hashlib.sha256(('jtnm-s1-depth32-v1:'+str(key)).encode()).digest()[:8],'big')
    rng=np.random.default_rng(seed)
    return [(rng.choice(n,DEPTH,replace=False),rng.permutation(DEPTH)) for _ in range(DRAWS)]


def depth_metrics(t,e,a,b,draws):
    rows=[]
    for ix,perm in draws:
        x,y,u,v=t[ix],e[ix],a[ix],b[ix]
        m=metrics(x,y,u,v)
        if np.isfinite(m['between_fraction']):
            m['permuted_TV']=tv(joint(u,v[perm]))
            m['TV_excess']=m['niche_TV']-m['permuted_TV']
            m['split_crossproduct']=float(np.sum(cov(u[:16],v[:16])*cov(u[16:],v[16:])))
        rows.append(m)
    # Ratios describe the mean of defined draws; retain count and do not impute.
    z=pd.DataFrame(rows)
    return dict(**z.mean().to_dict(),valid_depth_draws=int(z.between_fraction.notna().sum()))


def summaries(taxa):
    # taxon keys stay only in memory; no record-level or per-taxon export.
    assert sum(len(t['t']) for t in taxa)>0
    records=[]
    for t in taxa:
        x,e=t['t'],t['e'];n=len(x);key=t['key']
        rel,nconst=relative(x);rel_e,nconst_e=relative(e)
        draws=depth_indices(n,key) if n>=MIN_RECORDS else None
        for h in H:
            bg=soft(e,h);br=soft(rel_e,h)
            for rep,z,b in zip(REPS,(x,rel,rel),(bg,bg,br)):
                a=soft(z,h)
                meta=dict(taxon=key,records=n,bandwidth=h,representation=rep,constant_trait_axes=nconst,constant_climate_axes=nconst_e)
                records.append(dict(**meta,depth='full',valid_depth_draws=0,**metrics(x,e,a,b)))
                if draws is not None:
                    records.append(dict(**meta,depth='depth32',**depth_metrics(x,e,a,b,draws)))
    d=pd.DataFrame(records)
    assert not d.duplicated(['taxon','bandwidth','representation','depth']).any()
    stats=[];rhos=[];bins=[]
    for (h,rep,dep),g in d.groupby(['bandwidth','representation','depth'],sort=True):
        scopes=[('all_available',g),('ge40',g[g.records>=MIN_RECORDS])] if dep=='full' else [('ge40',g)]
        for scope,q in scopes:
            meta=dict(bandwidth=h,representation=rep,depth=dep,scope=scope)
            valid=q[q.between_fraction.notna()]
            row=dict(**meta,taxa=len(q),original_records=int(q.records.sum()),
                singleton_taxa=int((q.records==1).sum()),structure_taxa=len(valid),
                undefined_structure_taxa=len(q)-len(valid),constant_trait_axis_count=int(q.constant_trait_axes.sum()),
                constant_climate_axis_count=int(q.constant_climate_axes.sum()),valid_depth_draws=int(q.valid_depth_draws.sum()))
            for c in METRICS:
                v=q[c].dropna();row[c+'_n']=len(v)
                row[c+'_mean']=float(v.mean()) if len(v) else np.nan
                row[c+'_median']=float(v.median()) if len(v) else np.nan
            stats.append(row)
            if scope!='ge40':continue
            for x,y in [('ITV','breadth'),('ITV','excess_fraction'),('breadth','excess_fraction'),('breadth','niche_TV'),('breadth','TV_excess'),('breadth','split_crossproduct')]:
                v=q[[x,y]].dropna()
                rho=v[x].corr(v[y],method='spearman') if len(v)>1 and v[x].nunique()>1 and v[y].nunique()>1 else np.nan
                rhos.append(dict(**meta,x=x,y=y,taxa=len(v),rho=rho))
            if len(valid)>=8:
                # Order by observed breadth; equal-count descriptive bins, stable tie rule.
                for i,idx in enumerate(np.array_split(np.arange(len(valid)),4),1):
                    v=valid.sort_values(['breadth','taxon'],kind='stable').iloc[idx]
                    row=dict(**meta,breadth_quartile=i,taxa=len(v))
                    for c in METRICS:row[c+'_mean']=float(v[c].mean())
                    bins.append(row)
    return pd.DataFrame(stats),pd.DataFrame(rhos),pd.DataFrame(bins)


def selftest():
    # Exact hard-membership cases, each with the same trait and climate marginals.
    t=np.array([[0.],[0.],[1.],[1.]])
    a=np.eye(2)[t[:,0].astype(int)]
    e=np.array([[-2.],[-1.],[1.],[2.]])
    b=np.eye(4)
    directional=metrics(t,e,a,b)
    nonlin=metrics(t,e[[0,3,1,2]],a,b[[0,3,1,2]])
    # For shared case use a truly crossed joint rather than order assumptions.
    shared=metrics(np.repeat([[0.],[1.]],4,axis=0),np.tile(e,(2,1)),np.repeat(np.eye(2),4,axis=0),np.tile(b,(2,1)))
    np.testing.assert_allclose([directional['between_fraction'],nonlin['between_fraction'],shared['between_fraction']],[.9,0,0],atol=TOL)
    np.testing.assert_allclose([directional['niche_TV'],nonlin['niche_TV'],shared['niche_TV']],[.5,.5,0],atol=TOL)
    # Exact random-pairing expectation with probabilistic, uneven states.
    a=np.array([[.9,.1],[.3,.7],[.6,.4],[.2,.8]])
    m=metrics(t,e,a,b)
    vals=[metrics(t,e[list(p)],a,b[list(p)])['between_fraction'] for p in itertools.permutations(range(4))]
    np.testing.assert_allclose(np.mean(vals),m['null_fraction'],atol=TOL)
    # Compressed trait range can conceal identical relative dependence.
    rng=np.random.default_rng(123);x=rng.normal(size=(4096,3));y=rng.normal(size=(4096,5));y[:,0]=x[:,0]+.2*rng.normal(size=len(x))
    rel,_=relative(x);tiny=x*.025;rel_tiny,_=relative(tiny);c=soft(y,.6)
    m1=metrics(x,y,soft(x,.6),c);m2=metrics(tiny,y,soft(tiny,.6),c)
    m3=metrics(tiny,y,soft(rel_tiny,.6),c);m4=metrics(x,y,soft(rel,.6),c)
    np.testing.assert_allclose(m3['between_fraction'],m4['between_fraction'],atol=TOL)
    assert m1['between_fraction']>10*m2['between_fraction']
    assert m3['niche_TV']>m2['niche_TV']
    # Climate compression hides fine-scale distribution dependence too; relative
    # climate states change TV but never the continuous breadth or its partition.
    ey=y*.025;ry,_=relative(y);rey,_=relative(ey)
    mc=metrics(tiny,ey,soft(rel_tiny,.6),soft(ey,.6))
    mr=metrics(tiny,ey,soft(rel_tiny,.6),soft(rey,.6))
    mb=metrics(x,y,soft(rel,.6),soft(ry,.6))
    np.testing.assert_allclose([mr['between_fraction'],mr['niche_TV']],[mb['between_fraction'],mb['niche_TV']],atol=TOL)
    np.testing.assert_allclose([mc[k] for k in ('breadth','within','between','between_fraction')],[mr[k] for k in ('breadth','within','between','between_fraction')],atol=TOL)
    assert mr['niche_TV']>10*mc['niche_TV']
    # Degenerate support is missing, not assigned sharing.
    m0=metrics(x[:1],y[:1],soft(x[:1],.6),soft(y[:1],.6));assert np.isnan(m0['between_fraction'])
    draws=depth_indices(len(x),'test');dr2=depth_indices(len(x),'test')
    assert all(np.array_equal(p[0],q[0]) and np.array_equal(p[1],q[1]) and len(np.unique(p[0]))==DEPTH for p,q in zip(draws,dr2))
    v=depth_metrics(x,y,soft(x,.6),c,draws);assert v['valid_depth_draws']==DRAWS and v['split_crossproduct']>0
    # End-to-end small synthetic cohort and exact output support.
    demo=[dict(key=str(i),t=x[:n],e=y[:n]) for i,n in enumerate([1,5,40,48,56,64,72,80,88,96])]
    s,r,q=summaries(demo);assert len(s)==18 and len(r)==72 and len(q)==48
    assert set(s[s.scope=='ge40'].taxa)=={8} and set(s[s.scope=='all_available'].taxa)=={10}
    print(json.dumps(dict(status='PASS',random_pairing_expected=m['null_fraction'],random_pairing_enumerated=float(np.mean(vals)),
        ordinary_scale_between=m1['between_fraction'],compressed_global_between=m2['between_fraction'],
        compressed_relative_between=m3['between_fraction'],ordinary_relative_between=m4['between_fraction'],
        ordinary_scale_TV=m1['niche_TV'],compressed_global_TV=m2['niche_TV'],compressed_relative_TV=m3['niche_TV'],
        compressed_climate_global_TV=mc['niche_TV'],compressed_climate_relative_TV=mr['niche_TV'],
        uncompressed_both_relative_TV=mb['niche_TV'],synthetic_summary_rows=len(s),
        synthetic_correlation_rows=len(r),synthetic_quartile_rows=len(q))),flush=True)


def execute(source,receipt,out):
    from analysis.v5 import part1_common_scale_bridge as B
    d,prov=B.load_source(source,receipt,B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    taxa,mean,sd=B.prepare(d,'photo_equal')
    keys=sorted(d.accepted_key.unique());assert len(keys)==len(taxa)==242
    prepared=[]
    for k,v in zip(keys,taxa):
        z=(v['z']-mean)/sd;assert z.shape[1]==8 and np.isfinite(z).all()
        prepared.append(dict(key=str(k),t=z[:,5:],e=z[:,:5]))
    n=np.array([len(v['t']) for v in prepared]);assert (len(n),n.sum(),(n==1).sum(),(n>=40).sum(),n[n>=40].sum())==(242,157822,36,81,156114)
    s,r,q=summaries(prepared)
    out.mkdir(parents=True,exist_ok=False)
    for name,v in [('summary',s),('correlations',r),('breadth_quartiles',q)]:
        assert not set(v)&{'taxon','obs_id','user_id','latitude','longitude','accepted_key'}
        v.to_csv(out/(name+'.csv'),index=False)
    rec=dict(status='COMPLETE',source=prov,taxa=242,records=157822,singletons=36,
        eligible_depth_taxa=81,eligible_depth_source_records=156114,depth=DEPTH,draws=DRAWS,
        bandwidths=list(H),representations=list(REPS),aggregate_only=True,no_pvalues=True,
        availability_adjusted=False,observer_independent=False)
    (out/'receipt.json').write_text(json.dumps(rec,indent=2)+'\n')
    print(s.to_string(index=False),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--self-test',action='store_true')
    for k in ('source','receipt','out'):p.add_argument('--'+k,type=Path)
    a=p.parse_args()
    if a.self_test:selftest()
    else:
        if any(getattr(a,k) is None for k in ('source','receipt','out')):p.error('requires authorized decoded S1 source and original receipt')
        execute(a.source,a.receipt,a.out)
