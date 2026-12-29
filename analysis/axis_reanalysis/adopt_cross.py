"""Post-hoc geographical contrast of the locked R1 model, only aggregate outputs."""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t as student_t
from analysis.v5 import r1_dyadic_spatial_phylogenetic as R
from axis_join import pair,read_axis
D,N=R.D,R.N

def compress(X,y,ii,jj,k):
    # General incidence graph, including the one null dimension of a bipartite graph.
    ZtZ=np.diag(np.bincount(np.r_[ii,jj],minlength=k).astype(float))
    np.add.at(ZtZ,(ii,jj),1);np.add.at(ZtZ,(jj,ii),1)
    ev,Q=np.linalg.eigh(ZtZ);keep=ev>1e-9
    half=(Q[:,keep]*np.sqrt(ev[keep]))@Q[:,keep].T
    inv=(Q[:,keep]/np.sqrt(ev[keep]))@Q[:,keep].T
    T=np.column_stack([X,y]);s=np.zeros((k,T.shape[1]))
    np.add.at(s,ii,T);np.add.at(s,jj,T)
    u=inv@s;outside=T.T@T-u.T@u
    return dict(n=len(y),p=X.shape[1],k=k,U=u,outside=(outside+outside.T)/2,half=half)

def main():
    ap=argparse.ArgumentParser()
    for k in ('source','receipt','out'):ap.add_argument('--'+k,type=Path,required=True)
    a=ap.parse_args()
    R.selftest()
    rng=np.random.default_rng(19);i,j=np.indices((6,7));i=i.ravel();j=j.ravel()+6
    X=np.column_stack([np.ones(len(i)),rng.normal(size=len(i))]);y=rng.normal(size=len(i));Z=np.eye(13)[i]+np.eye(13)[j]
    p=compress(X,y,i,j,13);K=np.eye(13);log=np.array([-2.])
    fit=R.profile(p,[R.transformed(p,K)],log,True)
    W=np.linalg.inv(np.eye(len(i))+np.exp(log[0])*Z@Z.T)
    np.testing.assert_allclose(fit['beta'],np.linalg.solve(X.T@W@X,X.T@W@y),atol=1e-10)
    d,_=D.B.load_source(a.source,a.receipt,D.B.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    raw=pd.read_csv(a.source,usecols=['obs_id','accepted_key','taxon_name'],dtype={'obs_id':str},low_memory=False)
    _,d,coverage=pair(d,raw.loc[d.index,'obs_id'],read_axis(Path("work/bio18_geo/private/axis")))
    assert (len(d),d.accepted_key.nunique())==(157493,241)
    taxa,mu,sd=D.B.prepare(d,'photo_equal');keys=list(d.groupby('accepted_key',sort=True).groups)
    z=[(t['z']-mu)/sd for t in taxa];n=np.array([len(v) for v in z])
    t=pd.read_csv(D.S.MAP);lab=D.resolve(raw,keys,dict(zip(t.species,t.scheme+':'+t.section)))
    assert int((lab!='unmapped').sum()) in (99,100)
    # Predeclared conservative bounding boxes; all sampled native points must lie inside.
    # Exclude mixed, tropical, or ambiguous ranges including the Bering region.
    def region(g):
        lat,lon=np.asarray(g).T
        if np.all((lat>=15)&(lon>=-170)&(lon<=-50)):return 'NA'
        if np.all((lat>=15)&(lon>=-15)&(lon<=170)):return 'OW'
        return 'other'
    r=np.array([region(t['geo']) for t in taxa]);ix=np.flatnonzero(r!='other')
    l=lab[ix];na=np.flatnonzero(r[ix]=='NA');ow=np.flatnonzero(r[ix]=='OW')
    assert len(na)>=10 and len(ow)>=10
    i,j=np.meshgrid(na,ow,indexing='ij');i=i.ravel();j=j.ravel();aa,bb=ix[i],ix[j]
    clim=[v[:,:5] for v in z];g1=D.climate_gram(clim,D.SEEDS[0]);g2=D.climate_gram(clim,D.SEEDS[1])
    C,_,_=D.normalized((g1+g2)/2)
    hdr=[D.hdr(v[:,5:],.25) for v in z]
    V=np.array([D.trait_pair(hdr[u],hdr[v])[:2] for u,v in zip(aa,bb)])
    G,rms=R.spatial_kernel(taxa)
    X,names,drop=R.design(n[ix],i,j,C[aa,bb],rms[aa,bb],l)
    y=R.scale(V[:,1]);K=[np.eye(len(ix)),R.norm_kernel(G[np.ix_(ix,ix)])]
    S=R.section_kernel(l)
    if S is not None:K.append(S)
    c=compress(X,y,i,j,len(ix));out=R.fit(c,K)
    if not out['gate']:raise RuntimeError('cross model optimization gate failed')
    blocks=np.array(['section:'+s if s!='unmapped' else 'taxon:'+str(k) for k,s in enumerate(l)])
    vals=[]
    for g in np.unique(blocks):
        keep=blocks!=g;ids=np.flatnonzero(keep);edge=keep[i]&keep[j]
        mapping=np.full(len(ix),-1);mapping[ids]=np.arange(len(ids))
        try:
            xx,_,_=R.rank_design(X[edge],names)
            dd=compress(xx,y[edge],mapping[i[edge]],mapping[j[edge]],len(ids))
            vv=R.fit(dd,[k[np.ix_(ids,ids)] for k in K])
            if vv['gate']:vals.append(float(vv['beta'][-1]))
        except (ValueError,np.linalg.LinAlgError):pass
    v=np.array(vals);b=float(out['beta'][-1]);m=len(v)
    se=np.sqrt((m-1)/m*np.sum((v-v.mean())**2)) if m>1 else np.nan
    ci=student_t.ppf(.975,m-1)*se if m>1 else np.nan
    assert m==len(np.unique(blocks))
    res=dict(NA_taxa=len(na),OW_taxa=len(ow),pairs=len(i),beta=b,lo=b-ci,hi=b+ci,blocks_total=len(np.unique(blocks)),blocks_success=m,affinity_range=[float(C[aa,bb].min()),float(C[aa,bb].max())],mean_overlap=float(V[:,1].mean()),gate=out['gate'],fixed_columns=names,dropped=drop,metric=N.METRICS[1])
    a.out.mkdir(parents=True,exist_ok=True);(a.out/'cross_continent.json').write_text(json.dumps(res,indent=2)+'\n');print(res,flush=True)
if __name__=='__main__':main()
