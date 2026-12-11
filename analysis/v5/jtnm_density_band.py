"""Native-density bands on the frozen D1 PC3 lattice; aggregate only.
Zones use the raw reference KDE, not the target or adjusted KDE.
No new data retrieval, predictor fit, causal or physiological niche claim.
"""
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd

TOL=1e-8
LEVELS=('low','middle','high')
ZONES=('core50','ring50_95','outside95')
FLOORS=(1e-4,1e-3)


def zones(p):
    a=np.sort(p.ravel())[::-1]
    c=np.cumsum(a)
    t=[a[min(len(a)-1,int(np.searchsorted(c,q)))] for q in (.5,.95)]
    assert min(t)>0
    return np.where(p>=t[0],0,np.where(p>=t[1],1,2))


def profiles(j0,j1,zones0,raw0):
    """Exact finite smoothed mixture arithmetic; missing native mass bounded.
    j0,j1: category-by-climate-cell probabilities under one fixed measure.
    """
    p=j0.sum(0);q=j1.sum(0)
    np.testing.assert_allclose([p.sum(),q.sum()],1.,atol=TOL,rtol=0)
    h0=np.divide(j0,p,out=np.zeros_like(j0),where=p>0)
    h1=np.divide(j1,q,out=np.zeros_like(j1),where=q>0)
    shared=np.minimum(p,q)
    overall=j1.reshape(3,-1).sum(1)-j0.reshape(3,-1).sum(1)
    rows=[];pieces=[]
    for k,name in enumerate(ZONES):
        mask=zones0==k
        b0=float(p[mask].sum());b1=float(q[mask].sum())
        a0=j0[:,mask].sum(1);a1=j1[:,mask].sum(1)
        s=shared[mask];sm=float(s.sum())
        ok=min(b0,b1)>TOL
        x0=a0/b0 if b0>0 else np.zeros(3)
        x1=a1/b1 if b1>0 else np.zeros(3)
        # If either arm is absent its conditional is unidentified. Keep the
        # observed marginal difference but never assign a two-mixture split.
        c=(b1-b0)*(x0+x1)/2 if ok else np.full(3,np.nan)
        w=(b0+b1)*(x1-x0)/2 if ok else np.full(3,np.nan)
        if ok:np.testing.assert_allclose(c+w,a1-a0,atol=TOL,rtol=0)
        pieces.append((c,w,a1-a0))
        common0=(h0[:,mask]*s).sum(1)/sm if sm>TOL else np.full(3,np.nan)
        common1=(h1[:,mask]*s).sum(1)/sm if sm>TOL else np.full(3,np.nan)
        for t,level in enumerate(LEVELS):
            row=dict(zone=name,level=level,reference_zone_mass=b0,target_zone_mass=b1,
                common_climate_mass=sm,reference_joint_mass=float(a0[t]),target_joint_mass=float(a1[t]),
                reference_frequency=float(x0[t]) if b0>TOL else np.nan,
                target_frequency=float(x1[t]) if b1>TOL else np.nan,
                frequency_delta=float(x1[t]-x0[t]) if ok else np.nan,
                composition_component=float(c[t]),within_zone_component=float(w[t]),
                joint_mass_delta=float(a1[t]-a0[t]),common_reference_frequency=float(common0[t]),
                common_target_frequency=float(common1[t]),common_frequency_delta=float(common1[t]-common0[t]))
            for floor in FLOORS:
                keep=mask&(raw0>=floor*raw0.max())&(p>0)
                known=float(q[keep].sum());miss=max(0.,b1-known)
                predicted=float((h0[t,keep]*q[keep]).sum())
                tag='1e4' if floor==1e-4 else '1e3'
                row['represented_mass_'+tag]=known/b1 if b1>TOL else np.nan
                row['transport_residual_lower_'+tag]=(a1[t]-predicted-miss)/b1 if b1>TOL else np.nan
                row['transport_residual_upper_'+tag]=(a1[t]-predicted)/b1 if b1>TOL else np.nan
            rows.append(row)
    np.testing.assert_allclose(sum(x[2] for x in pieces),overall,atol=TOL,rtol=0)
    if all(np.isfinite(x[0]).all() for x in pieces):
        np.testing.assert_allclose(sum(x[0]+x[1] for x in pieces),overall,atol=TOL,rtol=0)
    return rows, float(shared.sum())


def self_test():
    # Climate distribution shifts, but trait frequencies conditional on each
    # cell stay unchanged: same-cell transport and shared comparisons are zero.
    p=np.array([.4,.3,.2,.1]);q=np.array([.1,.2,.3,.4])
    h=np.array([[.5,.3,.2,.1],[.3,.4,.4,.3],[.2,.3,.4,.6]])
    z=zones(p);rows,_=profiles(h*p,h*q,z,p)
    assert max(abs(r['common_frequency_delta']) for r in rows if np.isfinite(r['common_frequency_delta']))<TOL
    assert max(abs(r['transport_residual_lower_1e4']) for r in rows if np.isfinite(r['transport_residual_lower_1e4']))<TOL
    # Same climate probabilities but different phenotype marginals: no zone
    # composition term. Negative and positive changes must both be retained.
    h2=h.copy();h2[0]-=.05;h2[2]+=.05
    rows,_=profiles(h*p,h2*p,z,p)
    assert max(abs(r['composition_component']) for r in rows if np.isfinite(r['composition_component']))<TOL
    np.testing.assert_allclose(sum(r['joint_mass_delta'] for r in rows if r['level']=='high'),.05,atol=TOL)
    # Unsupported new climate: full target transported conditional lies in the
    # interval obtained by assigning unknown mass either zero or one.
    p=np.array([.6,.4,0.]);q=np.array([.2,.3,.5]);h=np.ones((3,3))/3
    rows,_=profiles(h*p,h*q,zones(p),p)
    r=next(r for r in rows if r['zone']=='outside95' and r['level']=='high')
    assert r['represented_mass_1e4']==0 and r['transport_residual_lower_1e4']<0<r['transport_residual_upper_1e4']
    # Tie preservation at HDR boundaries.
    assert (zones(np.array([.25,.25,.25,.25]))==0).all()
    print('PASS native density bands, joint mass, conditional transport and missing-mass bounds',flush=True)


def main():
    import hashlib
    from zipfile import ZipFile
    from analysis.v5 import jtnm_state_niche as Q
    A,C,G,S,T,R,F,N,U,D=Q.A,Q.C,Q.G,Q.S,Q.T,Q.R,Q.F,Q.N,Q.U,Q.D
    OUT=A.ROOT/'jtnm_density_band';OUT.mkdir(parents=True,exist_ok=False)
    T.OUT=OUT
    # Current same-job v0.3 results have already passed exact D1 replay.
    old=pd.read_csv(Q.OUT/'states.csv',dtype={'region':str,'continent':str})
    base=pd.read_csv(Q.OUT/'partitions.csv',dtype={'region':str,'continent':str})
    rec=json.loads((Q.OUT/'receipt.json').read_text())
    assert rec['cohort']==161089 and rec['status']=='COMPLETE' and len(old)==1152 and len(base)==128
    keys=Q.KEY+['adjustment'];ref=old[old.partition.eq('chroma')].set_index(keys+['state']);bref=base[base.partition.eq('chroma')].set_index(keys)
    assert len(ref)==96 and len(bref)==32 and ref.index.is_unique and bref.index.is_unique
    assert hashlib.sha256(Q.V.BASE.read_bytes()).hexdigest()==Q.V.SHA
    with ZipFile(Q.V.BASE) as z:assert z.testzip() is None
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
    rows=[];errors=[];total=0
    for sp,g in wild.groupby('taxon_name',sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values('obs_id',kind='stable'),env,ref_ids)
        assert (len(sn),len(si))=={'Cirsium arvense':(45875,40577),'Cirsium vulgare':(30560,44077)}[sp]
        n=len(sn);total+=n+len(si)
        a,b=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float));assert tuple(S.TRAITS)==Q.TRAITS
        y=np.vstack((a,b));cut=np.quantile(a,[.2,.8],axis=0);lab=Q.states(y,cut)[:,0]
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
                    z0=zones(L0.p)
                    j0=np.stack([L0.smooth(lab[ids0]==k) for k in range(3)])
                    j1=np.stack([L1.smooth(lab[ids1]==k) for k in range(3)])
                    np.testing.assert_allclose(j0.sum(0),L0.p,atol=TOL,rtol=0);np.testing.assert_allclose(j1.sum(0),L1.p,atol=TOL,rtol=0)
                    for adj,v0,v1 in [('raw',np.ones_like(L0.p),np.ones_like(L1.p)),('common_availability',f0,f1)]:
                        m=dict(species=sp,comparison=cmp,scale='all',region='all',continent='all',background=bg,weight=mode,adjustment=adj)
                        key=tuple(m[k] for k in keys)
                        r0=j0*v0/(L0.p*v0).sum();r1=j1*v1/(L1.p*v1).sum()
                        rr,overlap=profiles(r0,r1,z0,L0.p)
                        errors.append(abs((1-overlap)-float(bref.loc[key,'climate_TV'])))
                        for j,label in enumerate(LEVELS):
                            source=ref.loc[key+(label,)]
                            errors.extend([abs(float(r0[j].sum())-source.reference_state_mass),abs(float(r1[j].sum())-source.target_state_mass)])
                        # ESS for zone and exact shared climate mass, using the
                        # original record weights and adjoint (no row export).
                        p0=r0.sum(0);p1=r1.sum(0);sh=np.minimum(p0,p1)
                        for k,name in enumerate(ZONES):
                            mask=z0==k;ss={}
                            for prefix,L,ids,v,pr in [('reference',L0,ids0,v0,p0),('target',L1,ids1,v1,p1)]:
                                for typ,ratio in [('zone',v*mask),('common',v*np.divide(sh,pr,out=np.zeros_like(pr),where=pr>0)*mask)]:
                                    w=L.w*C.adjoint(L,ratio);ess=D.effective(w,user[ids]) if w.sum()>TOL else (0.,0.)
                                    ss[prefix+'_'+typ+'_record_ESS'],ss[prefix+'_'+typ+'_observer_ESS']=ess
                            ss['zone_adequate']=all(ss[p+'_zone_record_ESS']>=20 and ss[p+'_zone_observer_ESS']>=10 for p in ('reference','target'))
                            ss['common_adequate']=all(ss[p+'_common_record_ESS']>=20 and ss[p+'_common_observer_ESS']>=10 for p in ('reference','target'))
                            rows.extend(dict(**m,**r,**ss) for r in rr if r['zone']==name)
                    del L0,L1,j0,j1
                del B0,B1
        print(sp,'native climate-density bands complete',flush=True)
    assert total==161089 and len(rows)==288 and max(errors)<TOL
    tab=pd.DataFrame(rows);assert not tab.duplicated(keys+['zone','level']).any()
    assert not set(tab)&{'obs_id','user_id','latitude','longitude','coordinate','siteid'}
    tab.to_csv(OUT/'bands.csv',index=False)
    receipt=dict(status='COMPLETE',cohort=total,rows=len(tab),specifications=32,max_v03_replay_error=max(errors),aggregate_only=True,no_causal_inference=True,zone_definition='raw reference 50% and 95% HDR, ties included',support_floors=list(FLOORS))
    (OUT/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(json.dumps(receipt),flush=True)

if __name__=='__main__':
    if '--self-test' in sys.argv:self_test()
    else:main()
