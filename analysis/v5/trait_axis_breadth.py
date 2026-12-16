"""Climate given each continuous trait. No individual records exported."""
import numpy as np
import pandas as pd
from analysis.v5.part2_fixed_phenotype_state_niches import A,G,R,U
OUT=A.ROOT/'trait_axes'
N=1999
PAIRS=[('angle_rain',1,2),('angle_solar',1,4),('chroma_season',0,3)]
def cells(xy,deg):
    return np.unique(np.floor(xy/deg),axis=0,return_inverse=True)[1].ravel()
def tab(ix,b):
    return np.array([np.bincount(ix,weights=q) for q in b]).T
def fit(t,y,w,xy,deg,cut,seed):
    block=cells(xy,deg)
    low,high=t<cut[0],t>cut[1]
    base=[w,w*t,w*y,w*t*t,w*t*y,w*y*y]
    for flag in [low,high]:
        base.extend([w*flag,w*flag*y,w*flag*y*y])
    for scale in [1,5]:
        ix=cells(xy,scale)
        q=tab(ix,base[:3])
        u=t-(q[:,1]/q[:,0])[ix]
        v=y-(q[:,2]/q[:,0])[ix]
        base.extend([w*u*u,w*u*v])
    B=tab(block,base)
    weights=np.random.default_rng(seed).exponential(size=(N+1,len(B)))
    weights[0,:]=1
    a,b,c,d,e,f,l,g,h,r,j,k,dd,ee,dd5,ee5=(weights@B).T
    slope=(e-b*c/a)/(d-b*b/a)
    result=dict(slope=slope,local1=ee/dd,local5=ee5/dd5,
        corr=(e-b*c/a)/np.sqrt((d-b*b/a)*(f-c*c/a)),
        high_minus_low=j/r-g/l,low_var=h/l-(g/l)**2,high_var=k/r-(j/r)**2,
        all_var=f/a-(c/a)**2)
    assert min(l)>0 and min(r)>0
    np.testing.assert_allclose(slope[0],np.sum(w*(t-w@t)*(y-w@y))/np.sum(w*(t-w@t)**2),atol=1e-10)
    return result

def sensitivity():
    from analysis.v5.seasonal_exposure import normals
    w=pd.read_csv(A.ROOT/'private/focal_wild.csv.gz',dtype={'obs_id':str,'user_id':str},low_memory=False)
    assert len(w)==297622 and w.obs_id.is_unique
    v=A.load_three_axis(A.ROOT/'private/original-measured.csv.gz')
    w=w.drop(columns=[k for k in v if k!='obs_id'],errors='ignore').merge(v,on='obs_id',validate='one_to_one')
    cols=list(R.cols())
    ok=np.isfinite(w[cols].to_numpy(float)).all(1)
    for c in cols:
        if 'angle' in c or 'orientation' in c:ok &= w[c].between(0,180).to_numpy()
    w=w.loc[ok & w.range_state.isin(['native','introduced'])].sort_values('obs_id').reset_index(drop=True)
    data=normals(w,A.ROOT/'temp')
    t,p,s=[data[a].astype(float) for a in ['tavg','prec','srad']]
    x=np.column_stack([t.mean(1),t.std(1),p.sum(1),100*p.std(1)/(1+p.mean(1)),s.mean(1)])
    valid=np.isfinite(x).all(1)
    result=[]
    for sp in sorted(w.taxon_name.unique()):
        ids=[np.flatnonzero((w.taxon_name==sp)&(w.range_state==r)&valid) for r in ['native','introduced']]
        n,i=ids
        xn=x[n]
        z=(x-xn.mean(0))/xn.std(0)
        Y=w[cols].to_numpy(float)
        assert 'chroma' in cols[0] and 'angle' in cols[1]
        assert (len(n),len(i))=={'Cirsium arvense':(45875,40577),'Cirsium vulgare':(30560,44077)}[sp]
        y=(Y-Y[n].mean(0))/Y[n].std(0)
        for pair,col,axis in PAIRS:
            cut=np.quantile(y[n,col],[.2,.8])
            for mode in U.MODES:
                for deg in [5,10]:
                    data=[]
                    for side,ix in enumerate(ids):
                        f=w.loc[ix]
                        wt=G.weight(f.user_id.to_numpy(),mode)
                        data.append(fit(y[ix,col],z[ix,axis],wt,f[['latitude','longitude']].to_numpy(float),deg,cut,63981+side))
                    left,right=data
                    delta={k:right[k]-left[k] for k in left}
                    mult={k:right[k]/left[k] for k in ['low_var','high_var','all_var']}
                    mult['ratio_high_over_low']=mult['high_var']/mult['low_var']
                    for arm,stats in zip(['native','introduced','difference','ratio'],[left,right,delta,mult]):
                        for metric,draw in stats.items():
                            assert np.isfinite(draw).all()
                            lo,hi=np.quantile(draw[1:],[.025,.975])
                            qlo,qhi=np.quantile(draw[1:],[.05/6,1-.05/6])
                            result.append(dict(species=sp,pair=pair,weight=mode,deg=deg,arm=arm,metric=metric,estimate=draw[0],lo=lo,hi=hi,lo3=qlo,hi3=qhi))
    assert len(result)==672
    OUT.mkdir(parents=True,exist_ok=False)
    pd.DataFrame(result).to_csv(OUT/'axes.csv',index=False)

if __name__=='__main__':
    sensitivity()
