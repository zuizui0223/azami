"""Weighted regional moments and fixed-geography decomposition; no source access."""
import numpy as np
TOL=1e-8

def close(a,b): np.testing.assert_allclose(a,b,atol=TOL,rtol=TOL)

def group_stats(z,w,g,k):
    z=np.asarray(z,float);w=np.asarray(w,float);g=np.asarray(g,int)
    assert z.ndim==2 and len(z)==len(w)==len(g)>0 and np.isfinite(z).all()
    assert np.isfinite(w).all() and (w>=0).all() and ((g>=0)&(g<k)).all()
    mass=np.bincount(g,weights=w,minlength=k)
    sq=np.bincount(g,weights=w*w,minlength=k)
    count=np.bincount(g,weights=(w>0).astype(float),minlength=k).astype(int)
    ess=np.divide(mass*mass,sq,out=np.zeros(k),where=sq>0)
    mu=np.zeros((k,z.shape[1]));var=mu.copy()
    for j in range(z.shape[1]):
        a=np.bincount(g,weights=w*z[:,j],minlength=k)
        mu[:,j]=np.divide(a,mass,out=np.zeros(k),where=mass>0)
        b=np.bincount(g,weights=w*(z[:,j]-mu[g,j])**2,minlength=k)
        var[:,j]=np.divide(b,mass,out=np.zeros(k),where=mass>0)
    close(mass.sum(),w.sum());assert (var>=0).all()
    return dict(mass=mass,ess=ess,count=count,mean=mu,var=var)

def partition(s,h):
    h=np.asarray(h,float);assert (h>=0).all();close(h.sum(),1.)
    assert np.all((h==0)|(s['mass']>0))
    mu=h@s['mean'];within=h@s['var'];between=h@((s['mean']-mu)**2)
    total=within+between
    close(total,h@(s['var']+s['mean']**2)-mu**2)
    return np.stack([within,between,total])

def fixed_weights(base,sub,eligible,floor,mode):
    assert mode in ('equal_region','common_region_mass')
    pm=base['mass']/base['mass'].sum()
    qm=sub['mass']/sub['mass'].sum() if sub['mass'].sum()>0 else np.zeros_like(pm)
    ok=eligible&(base['ess']>=floor)&(sub['ess']>=floor)
    m=np.minimum(pm,qm)*ok
    h=ok.astype(float) if mode=='equal_region' else m.copy()
    r=dict(eligible_regions=int(eligible.sum()),supported_regions=int(ok.sum()),
           base_mass_supported=float(pm[ok].sum()),restricted_mass_supported=float(qm[ok].sum()),
           shared_region_mass=float(m.sum()),eligible_base_mass=float(pm[eligible].sum()),
           eligible_restricted_mass=float(qm[eligible].sum()))
    if h.sum()<=0:return r,None,None,ok
    h/=h.sum();return r,partition(base,h),partition(sub,h),ok

def ratio(a,b):return float(a/b) if b>0 else None

def pair_ratio(a,b,ea,eb):
    if ea<=1 or eb<=1:return None
    return ratio(a/(1-1/ea),b/(1-1/eb))

def selftest():
    rng=np.random.default_rng(20261211);z=rng.normal(size=(100,8));w=rng.random(len(z));w/=w.sum();g=np.arange(len(z))%5
    a=group_stats(z,w,g,5);err=0.
    for j in range(5):
        ok=g==j;v=w[ok]/w[ok].sum();mu=v@z[ok];vv=v@((z[ok]-mu)**2)
        close(a['mean'][j],mu);close(a['var'][j],vv);err=max(err,float(abs(a['var'][j]-vv).max()))
    p=partition(a,a['mass']/a['mass'].sum());close(p[2],w@((z-w@z)**2))
    r,b,c,ok=fixed_weights(a,a,np.ones(5,bool),2,'common_region_mass');close(b,c);close(r['shared_region_mass'],1.)
    # All climate differences are between regions, even when trait spread shrinks.
    g=np.repeat(np.arange(4),20);t=np.tile(np.linspace(-1,1,20),4);x=g.astype(float)*2
    z=np.column_stack([t,x]);w=np.ones(len(g))/len(g);a=group_stats(z,w,g,4)
    b=group_stats(z,w*(abs(t)<.5),g,4)
    r,c,d,ok=fixed_weights(a,b,np.ones(4,bool),2,'equal_region');assert ok.all();close(c[:,1],d[:,1]);assert d[2,0]<c[2,0]
    # Climate sorting within every region: narrower trait range narrows climate.
    z=np.column_stack([t,t+g*2]);a=group_stats(z,w,g,4);b=group_stats(z,w*(abs(t)<.5),g,4)
    r,c,d,ok=fixed_weights(a,b,np.ones(4,bool),2,'equal_region');close(c[1,1],d[1,1]);assert d[0,1]<c[0,1]
    r,c,d,ok=fixed_weights(a,b,np.ones(4,bool),50,'equal_region');assert c is None and d is None and not ok.any()
    print({'status':'PASS','max_direct_variance_error':err,'geography_only':True,'within_sorting':True,'empty_support':True})

if __name__=='__main__':selftest()
