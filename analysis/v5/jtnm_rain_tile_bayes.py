"""Bayesian sensitivity on already exported introduced-CV climate-tile medians.
No original individual observation access or hierarchical/spatial inference.
"""
import argparse,hashlib,json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy.stats import t
from scipy.spatial import ConvexHull

SHA='08aec72894821a6985ac3b39cb48552b8088d650dd78077a79a55229bdf9e174'
AX=['chelsa_bio12','chelsa_bio15','chelsa_bio01','chelsa_bio04','chelsa_rsds_mean']
Y='corolla_lab_chroma_median'
NAMES=['intercept','BIO12','BIO15','BIO12_x_BIO15','BIO01','BIO04','RSDS']
RAIN=[400.,695.,1000.,1300.]
TAUS=[.5,1.,2.]
SEED=29115; NDRAW=100000

def fit(X,y,tau):
    a0,b0=2.,9.
    P0=np.diag([.01]+[tau**-2]*(X.shape[1]-1))
    P=P0+X.T@X
    V=np.linalg.solve(P,np.eye(len(P))); V=(V+V.T)/2
    m=np.linalg.solve(P,X.T@y)
    a=a0+len(y)/2
    b=b0+.5*((y-X@m)@(y-X@m)+m@P0@m)
    np.testing.assert_allclose(b,b0+.5*(y@y-m@P@m),atol=1e-9)
    np.testing.assert_allclose(P@V,np.eye(len(P)),atol=1e-9)
    assert np.linalg.eigvalsh(V).min()>0 and b>0
    return m,V,a,b

def contrast(m,V,a,b,c):
    c=np.asarray(c); loc=float(c@m); scale=float(np.sqrt(b/a*(c@V@c)))
    assert scale>0
    df=2*a
    lo,hi=t.ppf([.025,.975],df,loc=loc,scale=scale)
    return dict(median=loc,lo95=float(lo),hi95=float(hi),prob_positive=float(t.cdf(loc/scale,df)),prob_gt_1=float(t.sf((1-loc)/scale,df)),scale=scale)

def hull_section(xy,x):
    # Actual projection support only; not multivariate covariate overlap.
    h=ConvexHull(xy); v=xy[h.vertices]; ys=[]
    for p,q in zip(v,np.roll(v,-1,axis=0)):
        if min(p[0],q[0])-1e-10<=x<=max(p[0],q[0])+1e-10:
            if abs(p[0]-q[0])<1e-12:
                ys.extend([p[1],q[1]])
            else:
                f=(x-p[0])/(q[0]-p[0]);ys.append(p[1]+f*(q[1]-p[1]))
    return (min(ys),max(ys)) if ys else (np.nan,np.nan)

def design(d):
    r,s,T,V,L=((d[c].to_numpy()-mu)/sd for c,mu,sd in zip(AX,[695.,29.2,10.,800.,15.],[500.,20.,5.,300.,3.]))
    return np.column_stack([np.ones(len(d)),r,s,r*s,T,V,L])

def test():
    rng=np.random.default_rng(291)
    a=rng.normal(size=(500,5));r,s,T,V,L=a.T
    X=np.column_stack([np.ones(len(a)),r,s,r*s,T,V,L]);y=1+.3*r-.1*s-2*r*s+rng.normal(size=len(a))
    m,V,a,b=fit(X,y,1.)
    c=np.eye(7)[3];assert contrast(m,V,a,b,c)['prob_positive']<1e-10
    y=X@np.array([0,0,0,0,0,0,0],float)
    m,V,a,b=fit(X,y,1.);assert abs(contrast(m,V,a,b,c)['prob_positive']-.5)<1e-12
    lo,hi=hull_section(np.array([[0,0],[0,2],[2,0],[2,2]]),1);assert (lo,hi)==(0,2)
    print('PASS synthetic interaction/null, posterior and hull identities')

def run(source,out):
    test();assert hashlib.sha256(source.read_bytes()).hexdigest()==SHA
    with ZipFile(source) as z:
        assert z.testzip() is None and len(z.namelist())==39
        d=pd.read_csv(z.open('vulgare_tiles.csv'))
    assert len(d)==290 and not d.duplicated(['scope','view','x','y']).any()
    assert d[AX+[Y]].notna().all(axis=1).equals(d.n>=5)
    assert (d.rare_n<=d.n).all()
    rows=[];ders=[];summ=[];sup=[];rng=np.random.default_rng(SEED)
    for (scope,view),g in d.groupby(['scope','view'],sort=True):
        s=g[g.n>=5].copy();assert s[AX+[Y]].notna().all().all()
        sup.append(dict(scope=scope,view=view,tiles_total=len(g),tiles_complete=len(s),cells_total=int(g.n.sum()),cells_represented=int(s.n.sum()),rain_min=s.chelsa_bio12.min(),rain_max=s.chelsa_bio12.max(),season_min=s.chelsa_bio15.min(),season_max=s.chelsa_bio15.max()))
        X=design(s); y=s[Y].to_numpy()-30
        assert np.linalg.matrix_rank(X)==7
        for tau in TAUS:
            m,V,a,b=fit(X,y,tau); m0,V0,a0,b0=fit(np.delete(X,3,axis=1),y,tau)
            meta=dict(scope=scope,view=view,tau=tau,n_tiles=len(s))
            for j,name in enumerate(NAMES):
                q=contrast(m,V,a,b,np.eye(7)[j]);rows.append(dict(**meta,coefficient=name,**q))
            c=[]
            for rain in RAIN:
                r=(rain-695)/500; vec=np.array([0,0,1,r,0,0,0]);c.append(vec)
                hmin,hmax=hull_section(s[AX[:2]].to_numpy(),rain)
                ders.append(dict(**meta,rain_mm=rain,seasonality_hull_min=hmin,seasonality_hull_max=hmax,spans_native_season_cut=bool(hmin<29.2<hmax),**contrast(m,V,a,b,vec)))
            # Shared posterior draw, preserves joint uncertainty of derivatives.
            Z=rng.normal(size=(NDRAW,7))@np.linalg.cholesky(V).T
            draws=m+Z*np.sqrt(2*b/rng.chisquare(2*a,size=NDRAW))[:,None]
            dp=draws@np.array(c).T
            j=float(((dp[:,0]>0)&(dp[:,2]<0)).mean());mc=float(np.sqrt(j*(1-j)/NDRAW))
            mu=X@m; var=b/a*(1+np.einsum('ij,jk,ik->i',X,V,X)); lo,hi=t.ppf(.025,2*a,loc=mu,scale=np.sqrt(var)),t.ppf(.975,2*a,loc=mu,scale=np.sqrt(var))
            q=contrast(m,V,a,b,np.eye(7)[3]);
            summ.append(dict(**meta,prob_interaction_negative=1-q['prob_positive'],prob_dry_pos_wet_neg=j,joint_MCSE=mc,rmse_interaction=float(np.sqrt(np.mean((y-mu)**2))),rmse_additive=float(np.sqrt(np.mean((y-np.delete(X,3,axis=1)@m0)**2))),in_sample_predictive_95_coverage=float(((y>=lo)&(y<=hi)).mean()),posterior_residual_scale=float(np.sqrt(b/a)),design_condition=float(np.linalg.cond(X))))
    a,b,c,e=map(pd.DataFrame,[rows,ders,summ,sup]);assert (len(a),len(b),len(c),len(e))==(84,48,12,4)
    out.mkdir(parents=True,exist_ok=True)
    for name,x in [('coefficients',a),('derivatives',b),('summary',c),('support',e)]:x.to_csv(out/(name+'.csv'),index=False)
    receipt=dict(status='COMPLETE',sha256=SHA,source='historical introduced CV climate-space tile medians only',raw_fit=False,individual_hierarchical_model=False,synthetic_tests='PASS',rows={'coefficients':len(a),'derivatives':len(b),'summary':len(c),'support':len(e)},draws_per_setting=NDRAW,seed=SEED)
    (out/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print(e.to_string(index=False));print(c.round(6).to_string(index=False));print(b[b.tau==1].round(6).to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--out',type=Path,required=True);args=p.parse_args();run(args.source,args.out)
