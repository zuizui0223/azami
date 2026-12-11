"""Original five-axis climate balance within fixed native PC3 density bands.
Reuse authorized S2 cohort and existing D1/PC3 shared weights; aggregate only.
No new model fit, permissions, extrapolation, or causal inference.
"""
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd

TOL=1e-8
LEVELS=('low','middle','high')
RESOLUTIONS=('coarse','quintile')
MIN_RECORD_ESS=20
MIN_OBSERVER_ESS=10
MASS_EPS=1e-12


def bin_codes(x,cut):
    k=len(cut)+1
    labels=[np.searchsorted(cut[:,j],x[:,j],side='right') for j in range(x.shape[1])]
    return np.ravel_multi_index(tuple(labels),(k,)*x.shape[1]),k**x.shape[1]


def hist(c,w,k):
    return np.bincount(c,weights=w,minlength=k)


def grouped(c,w,lab,user,k):
    p=hist(c,w,k)
    joint=np.stack([hist(c,w*(lab==j),k) for j in range(3)])
    np.testing.assert_allclose(joint.sum(0),p,atol=TOL,rtol=0)
    sq=hist(c,w*w,k)
    pair,inv=np.unique(np.column_stack((c,user)),axis=0,return_inverse=True)
    u=np.bincount(inv,weights=w)
    usq=hist(pair[:,0],u*u,k)
    re=np.divide(p*p,sq,out=np.zeros_like(p),where=sq>0)
    ue=np.divide(p*p,usq,out=np.zeros_like(p),where=usq>0)
    h=np.divide(joint,p,out=np.zeros_like(joint),where=p>0)
    return p,h,(p>MASS_EPS)&(re>=MIN_RECORD_ESS-1e-9)&(ue>=MIN_OBSERVER_ESS-1e-9)


def moments(x,w):
    mu=w@x
    return mu,w@((x-mu)**2)


def compare(x,c,w,lab,user,k):
    """All arrays are local. w is normalized separately in each arm.
    Primary overlap uses only bins with sufficient ESS in BOTH arms.
    Native transport bounds use native-supported bins, no target imputation.
    """
    for a in range(2):
        assert x[a].shape==(len(c[a]),5) and len(w[a])==len(lab[a])==len(user[a])==len(c[a])
        assert np.isfinite(x[a]).all() and np.isfinite(w[a]).all() and (w[a]>=0).all()
        np.testing.assert_allclose(w[a].sum(),1.,atol=TOL,rtol=0)
    p0,h0,s0=grouped(c[0],w[0],lab[0],user[0],k)
    p1,h1,s1=grouped(c[1],w[1],lab[1],user[1],k)
    full=np.minimum(p0,p1);m=full*(s0&s1);alpha=float(m.sum())
    f0=h0@p0;f1=h1@p1
    pred=h0@(p1*s0);missing=max(0.,1-float(p1@s0.astype(float)))
    lo=f1-pred-missing;hi=f1-pred
    np.testing.assert_allclose(hi-lo,missing,atol=TOL,rtol=0)
    u0,v0=moments(x[0],w[0]);u1,v1=moments(x[1],w[1])
    row=dict(all_bin_overlap=float(full.sum()),supported_bin_overlap=alpha,
        reference_supported_mass=float(p0@(s0&s1).astype(float)),target_supported_mass=float(p1@(s0&s1).astype(float)),
        reference_supported_bins=int(s0.sum()),target_supported_bins=int(s1.sum()),common_supported_bins=int((m>0).sum()),
        target_native_supported_mass=1-missing,mean_abs_climate_mean_difference_before=float(np.abs(u1-u0).mean()),
        max_abs_climate_mean_difference_before=float(np.abs(u1-u0).max()),max_abs_climate_variance_difference_before=float(np.abs(v1-v0).max()))
    if alpha>MASS_EPS:
        m=m/alpha
        a0=np.divide(m,p0,out=np.zeros_like(m),where=p0>0)[c[0]]*w[0]
        a1=np.divide(m,p1,out=np.zeros_like(m),where=p1>0)[c[1]]*w[1]
        np.testing.assert_allclose(hist(c[0],a0,k),hist(c[1],a1,k),atol=TOL,rtol=0)
        np.testing.assert_allclose([a0.sum(),a1.sum()],1.,atol=TOL,rtol=0)
        mu0,va0=moments(x[0],a0);mu1,va1=moments(x[1],a1)
        g0=h0@m;g1=h1@m
        np.testing.assert_allclose([g0.sum(),g1.sum()],1.,atol=TOL,rtol=0)
        row.update(status='descriptive',mean_abs_climate_mean_difference_after=float(np.abs(mu1-mu0).mean()),
            max_abs_climate_mean_difference_after=float(np.abs(mu1-mu0).max()),max_abs_climate_variance_difference_after=float(np.abs(va1-va0).max()))
    else:
        g0=g1=np.full(3,np.nan)
        row.update(status='no_supported_overlap',mean_abs_climate_mean_difference_after=np.nan,
            max_abs_climate_mean_difference_after=np.nan,max_abs_climate_variance_difference_after=np.nan)
    return [dict(**row,level=label,reference_pc3_frequency=float(f0[j]),target_pc3_frequency=float(f1[j]),
        pc3_frequency_delta=float(f1[j]-f0[j]),reference_common5_frequency=float(g0[j]),target_common5_frequency=float(g1[j]),
        common5_frequency_delta=float(g1[j]-g0[j]),transport_residual_lower=float(lo[j]),transport_residual_upper=float(hi[j]))
        for j,label in enumerate(LEVELS)]


def self_test():
    # Native and introduced mix two five-axis climate bins differently,
    # but have identical conditional chroma. Equal-bin comparison must be zero.
    k=3;c=np.repeat(np.arange(2),100);lab=np.tile(np.repeat([0,1,2],[50,30,20]),2)
    lab[100:]=np.repeat([0,1,2],[20,30,50]);user=np.arange(200)
    x=np.column_stack([c]*5).astype(float)
    w0=np.repeat([.008,.002],100);w1=np.repeat([.002,.008],100)
    rr=compare([x,x],[c,c],[w0,w1],[lab,lab],[user,user],k)
    h=rr[2];np.testing.assert_allclose([h['pc3_frequency_delta'],h['common5_frequency_delta'],h['supported_bin_overlap'],h['transport_residual_lower'],h['transport_residual_upper']],[.18,0.,.4,0.,0.],atol=TOL)
    lab1=lab.copy();lab1[:10]=2;lab1[100:110]=2
    rr=compare([x,x],[c,c],[w0,w1],[lab,lab1],[user,user],k)
    np.testing.assert_allclose([rr[2]['common5_frequency_delta'],rr[2]['transport_residual_lower']],[.1,.1],atol=TOL)
    # The target-only bin is not assigned the native frequency.
    c1=c.copy();c1[100:]=2
    rr=compare([x,x],[c,c1],[w0,w1],[lab,lab],[user,user],k)
    np.testing.assert_allclose(rr[2]['target_native_supported_mass'],.2,atol=TOL)
    assert rr[2]['transport_residual_lower']<0<rr[2]['transport_residual_upper']
    # Many records from one observer do not satisfy the observer gate.
    rr=compare([x,x],[c,c],[w0,w1],[lab,lab],[np.zeros(200,dtype=int),user],k)
    assert rr[2]['status']=='no_supported_overlap' and rr[2]['supported_bin_overlap']==0
    z,n=bin_codes(x,np.tile([[.2],[.8]],(1,5)));assert n==243 and len(np.unique(z))==2
    print('PASS native-bin composition, within-bin shift, missing mass and observer ESS tests',flush=True)


def main():
    from analysis.v5 import jtnm_state_niche as Q
    from analysis.v5 import jtnm_density_band as B
    A,C,G,S,T,R,F,N,U,D=Q.A,Q.C,Q.G,Q.S,Q.T,Q.R,Q.F,Q.N,Q.U,Q.D
    OUT=A.ROOT/'jtnm_density_band_five_axis';OUT.mkdir(parents=True,exist_ok=False)
    T.OUT=OUT
    prior=A.ROOT/'jtnm_density_band'
    receipt=json.loads((prior/'receipt.json').read_text())
    keys=Q.KEY+['adjustment','zone','level']
    old=pd.read_csv(prior/'bands.csv',dtype={'region':str,'continent':str}).set_index(keys)
    assert receipt['status']=='COMPLETE' and receipt['cohort']==161089 and len(old)==288 and old.index.is_unique
    auth=A.authority_source((A.ROOT/'private/authority350.zip').read_bytes())
    wild=pd.read_csv(A.ROOT/'private/focal_wild.csv.gz',dtype={'obs_id':str,'user_id':str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild['_cell']=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values('obs_id').drop_duplicates(['taxon_name','range_state','_cell','user_id']).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path('analysis/v4/environment_source_metadata.json'),work=A.ROOT/'private/rasters')
    measured=A.load_three_axis(A.ROOT/'private/original-measured.csv.gz')
    wild=wild.drop(columns=[k for k in measured if k!='obs_id'],errors='ignore').merge(measured,on='obs_id',how='left',validate='one_to_one')
    total=0;rows=[];errors=[]
    for sp,g in wild.groupby('taxon_name',sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values('obs_id',kind='stable'),env,ref_ids)
        n=len(sn);assert (n,len(si))=={'Cirsium arvense':(45875,40577),'Cirsium vulgare':(30560,44077)}[sp];total+=n+len(si)
        a,b=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float));assert tuple(S.TRAITS)==Q.TRAITS
        y=np.vstack((a,b));lab=Q.states(y,np.quantile(a,[.2,.8],axis=0))[:,0]
        xx=np.vstack((x,t));cut=np.quantile(x,[.2,.4,.6,.8],axis=0)
        assert xx.shape==(n+len(si),5)
        codes={res:bin_codes(xx,cut[[0,3]] if res=='coarse' else cut) for res in RESOLUTIONS}
        e,env=D.scale_annual(sn,si,env,x,t)
        frame=pd.concat((sn,si),ignore_index=True)
        names,user=np.unique(frame.user_id.astype(str).to_numpy(),return_inverse=True)
        fold=np.array([S.M.fold(v) for v in names])[user]
        ni=np.arange(n);ii=np.arange(n,n+len(si));bn=env[env._range.eq('native')];bi=env[env._range.eq('introduced')]
        wn=g[g.range_state.eq('native')];wi=g[g.range_state.eq('introduced')]
        for cmp,ids0,ids1,bg0,bg1,w0,w1 in [('introduced_vs_native',ni,ii,bn,bi,wn,wi),('native_split_observer',ni[fold[:n]==0],ni[fold[:n]==1],bn,bn,wn,wn)]:
            for bg in D.BACKGROUNDS:
                nb=D.buffer(bg0,w0) if bg=='buffer200km' else bg0
                ib=D.buffer(bg1,w1) if bg=='buffer200km' else bg1
                p=nb[['pc0','pc1','pc2']].to_numpy(float);q=ib[['pc0','pc1','pc2']].to_numpy(float)
                extent=Q.bounds(np.vstack((e[ids0],e[ids1],p,q)))
                B0=Q.Lattice(p,nb._area_weight.to_numpy(float),extent).p;B1=Q.Lattice(q,ib._area_weight.to_numpy(float),extent).p
                _,_,f0,f1=D.analog(B0,B1)
                for mode in U.MODES:
                    L0=Q.Lattice(e[ids0],G.weight(user[ids0],mode),extent);L1=Q.Lattice(e[ids1],G.weight(user[ids1],mode),extent)
                    z=B.zones(L0.p)
                    for adj,v0,v1 in [('raw',np.ones_like(L0.p),np.ones_like(L1.p)),('common_availability',f0,f1)]:
                        p0=L0.p*v0/(L0.p*v0).sum();p1=L1.p*v1/(L1.p*v1).sum();sh=np.minimum(p0,p1)
                        meta=dict(species=sp,comparison=cmp,scale='all',region='all',continent='all',background=bg,weight=mode,adjustment=adj)
                        for k,zone in enumerate(B.ZONES):
                            mask=z==k;sm=float(sh[mask].sum());assert sm>0
                            w=[]
                            for L,v,pr in [(L0,v0,p0),(L1,v1,p1)]:
                                ratio=v*mask*np.divide(sh,pr,out=np.zeros_like(pr),where=pr>0)
                                raw=L.w*C.adjoint(L,ratio);err=abs(float(raw.sum())/float((L.p*v).sum())-sm);errors.append(err)
                                assert raw.sum()>0;w.append(raw/raw.sum())
                            m=dict(**meta,zone=zone,pc3_shared_mass=sm)
                            for res,(c,kbin) in codes.items():
                                rr=compare([xx[ids0],xx[ids1]],[c[ids0],c[ids1]],w,[lab[ids0],lab[ids1]],[user[ids0],user[ids1]],kbin)
                                for r in rr:
                                    key=tuple(dict(**m,level=r['level'])[a] for a in keys);o=old.loc[key]
                                    errors.extend([abs(sm-o.common_climate_mass),abs(r['reference_pc3_frequency']-o.common_reference_frequency),abs(r['target_pc3_frequency']-o.common_target_frequency)])
                                    rows.append(dict(**m,resolution=res,**r))
                    del L0,L1
                del B0,B1
        print(sp,'five-axis comparison within native density bands complete',flush=True)
    assert total==161089 and len(rows)==576 and max(errors)<TOL
    tab=pd.DataFrame(rows);assert not tab.duplicated(keys+['resolution']).any()
    assert not set(tab)&{'obs_id','user_id','latitude','longitude','coordinate','siteid','bin_id'}
    tab.to_csv(OUT/'five_axis_bands.csv',index=False)
    rec=dict(status='COMPLETE',cohort=total,rows=len(tab),specifications=64,max_density_band_replay_error=max(errors),
        min_record_ESS=MIN_RECORD_ESS,min_observer_ESS=MIN_OBSERVER_ESS,aggregate_only=True,no_new_fit=True,no_causal_inference=True,
        unresolved_rows=int(tab.status.ne('descriptive').sum()),scope='PC3 shared record weights then common original5 bins; not exact joint continuous match')
    (OUT/'receipt.json').write_text(json.dumps(rec,indent=2)+'\n');print(json.dumps(rec),flush=True)

if __name__=='__main__':
    if '--self-test' in sys.argv:self_test()
    else:main()
