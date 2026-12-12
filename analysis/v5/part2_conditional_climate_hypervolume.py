"""Paired conditional climate HDRs, fixed continuous trait quadrature.

All original sources supplied by existing authorized workflow. Aggregate output only.
"""
import hashlib,json,sys
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from analysis.v5 import itv_azami_continuous_geographic_niche as J

TOL=1e-8
STEP=J.STEP
SIG=J.H/STEP
RAD=int(4*SIG+.5)
G=np.exp(-.5*(np.arange(-RAD,RAD+1)/SIG)**2)
G/=G.sum()
METRICS=('TV','overlap','volume_ratio','reference_shared_volume',
 'loss_volume','gain_volume','replacement','expansion','contraction',
 'trace_delta','volume_broader','volume_narrower','volume_same','trace_broader')
GROUPS=('all','gain','loss','same')
SHA_A='ccac0c789d45929a450bc61c9acae19c936fd1442e47b3db16981947a3472e0f'
SHA_D='babc3757649f075fe21f65f9022076b9c48c01aa2e9fb2135d5c1ff6c7219143'
SHA_C='b4a2167948ad3d20b586f33cbc08219b24471f671d32e0c5cffa0825a7dc3a6e'

def seed(*x):
    return int.from_bytes(hashlib.sha256('|'.join(map(str,x)).encode()).digest()[:8],'little')

def close(a,b):
    np.testing.assert_allclose(a,b,atol=TOL,rtol=TOL)

def read(path,sha,member):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==sha
    with ZipFile(path) as z:
        assert z.testzip() is None
        return pd.read_csv(z.open(member),dtype={'region':str,'continent':str})

def kernel(base,frac,z):
    # Exact evaluation of the original separable trilinear deposition followed
    # by the finite Gaussian convolution, at one integer trait lattice point.
    def lookup(a):
        return np.where(abs(a)<=RAD,G[np.clip(a+RAD,0,2*RAD)],0.)
    d=z[None,:]-base
    return np.prod((1-frac)*lookup(d)+frac*lookup(d-1),axis=1)

def ess(v):
    s=float(v.sum());q=float(v@v)
    return s*s/q if q>0 else 0.

def arm(y,e,u,fold,w,r=None,adjust=None):
    assert len(y)==len(e)==len(u)==len(fold)==len(w)>0
    w=np.asarray(w,float);w=w/w.sum()
    r=np.ones(len(w)) if r is None else np.asarray(r,float)
    z=float(w@r);assert z>0 and np.all(r>=-TOL) and np.all(r<=1+TOL)
    a=y/STEP;b=np.floor(a).astype(np.int64)
    return dict(y=y,e=e,u=u,fold=fold,w=w,r=r,z=z,base=b,frac=a-b,adjust=adjust)

def ptrait(a,ext):
    return J.smooth(a['y'],a['w']*a['r']/a['z'],ext)[0]

def local(a,z,p):
    k=kernel(a['base'],a['frac'],z);w=a['w']*k;eff=w*a['r']
    close(eff.sum()/a['z'],p)
    v=np.bincount(a['u'],weights=eff)
    er,eo=ess(eff),ess(v)
    return w,eff,er,eo

def hdr(e,w,adjust=None):
    take=w>0
    if not take.any():return None
    x=e[take];v=w[take];v=v/v.sum()
    try:
        lo,hi=J.extent(x);p=J.smooth(x,v,(lo,hi))[0]
    except ValueError as exc:
        if str(exc)!='trait_lattice_memory_gate':raise
        return None
    if adjust is not None:
        f,b,c=adjust
        assert np.all(lo>=b) and np.all(hi<=c)
        sl=tuple(slice(int(l),int(h)) for l,h in zip(lo-b,hi-b))
        p=p*f[sl]
    s=p.sum()
    if s<=0:return None
    p/=s
    flat=np.sort(p.ravel())[::-1]
    cut=flat[min(np.searchsorted(np.cumsum(flat),.95),len(flat)-1)]
    mask=p>=cut;assert cut>0
    mass=float(p[mask].sum())
    assert mass>=.95-TOL
    tr=0.
    for j in range(3):
        v=p.sum(axis=tuple(k for k in range(3) if k!=j))
        x=np.arange(lo[j],hi[j])*STEP
        tr+=float(v@((x-v@x)**2))
    return (lo,hi,p,mask,int(mask.sum()),mass),tr

def geometry(U,a,b):
    g=U.geometry(a[0],b[0])
    vr=g['volume_ratio'];shared=g['reference_shared_volume']
    loss=1-shared;gain=vr-shared
    replace=min(loss,gain);exp=max(vr-1,0.);con=max(1-vr,0.)
    close(loss+gain,2*replace+exp+con)
    close(gain-loss,vr-1)
    d=b[1]-a[1]
    return dict(TV=g['TV'],overlap=g['overlap'],volume_ratio=vr,
       reference_shared_volume=shared,loss_volume=loss,gain_volume=gain,
       replacement=replace,expansion=exp,contraction=con,trace_delta=d,
       volume_broader=float(vr>1+TOL),volume_narrower=float(vr<1-TOL),
       volume_same=float(abs(vr-1)<=TOL),trace_broader=float(d>TOL))

def sample(a,w,rng,exclude):
    # Conditional observer sampling: one observation per selected observer;
    # original fixed global observer halves; no cross-arm observer reuse.
    selected=[];ids=[]
    for h in (0,1):
        take=(a['fold']==h)&(w>0)&~np.isin(a['u'],exclude)
        ix=np.flatnonzero(take)
        if not len(ix):return None,None
        user,inv=np.unique(a['u'][ix],return_inverse=True)
        if len(user)<8:return None,None
        mass=np.bincount(inv,weights=w[ix]);mass/=mass.sum()
        for j in rng.choice(len(user),8,replace=False,p=mass):
            k=ix[inv==j];prob=w[k]/w[k].sum()
            selected.append(int(rng.choice(k,p=prob)));ids.append(int(user[j]))
    assert len(set(ids))==16
    return np.array(selected),np.array(ids)

def depth(U,a,b,wa,wb,key):
    assert a['adjust'] is None and b['adjust'] is None
    out=[]
    for r in range(4):
        rng=np.random.default_rng(seed(*key,r))
        j,uid=sample(b,wb,rng,np.empty(0,int))
        if j is None:return None
        i,vid=sample(a,wa,rng,uid)
        if i is None:return None
        assert not np.intersect1d(uid,vid).size
        ha=hdr(a['e'][i],np.ones(16));hb=hdr(b['e'][j],np.ones(16))
        if ha is None or hb is None:return None
        out.append(geometry(U,ha,hb))
    return {k:float(np.mean([v[k] for v in out])) for k in METRICS}

def strata(p,q,c):
    d=q-p
    return np.where(d>J.TOL*c,1,np.where(d<-J.TOL*c,-1,0))

def summarize(meta,points,n,rep,mode,fullmass,overlap,out):
    for label,code in zip(GROUPS,(None,1,-1,0)):
        selected=[p for p in points if code is None or p['stratum']==code]
        good=[p for p in selected if p[mode] is not None]
        row=dict(**meta,quadrature_rep=rep,conditional_depth=mode,density_stratum=label,
            common_trait_mass=overlap,exact_stratum_common_fraction=fullmass[label],
            nodes=n,stratum_nodes=len(selected),supported_nodes=len(good),
            sampled_stratum_fraction=len(selected)/n,
            supported_common_fraction=len(good)/n,
            support_within_stratum=len(good)/len(selected) if selected else np.nan,
            status='descriptive' if good else 'no_supported_nodes')
        if selected:
            row['volume_broader_lower']=sum(p[mode]['volume_broader'] for p in good)/len(selected)
            row['volume_broader_upper']=row['volume_broader_lower']+(len(selected)-len(good))/len(selected)
        if good:
            for k in METRICS:row[k]=float(np.mean([p[mode][k] for p in good]))
            row['min_record_ESS']=min(p['record_ess'] for p in good)
            row['min_observer_ESS']=min(p['observer_ess'] for p in good)
            row['mean_log_density_ratio']=float(np.mean([p['log_ratio'] for p in good]))
            close(row['volume_broader']+row['volume_narrower']+row['volume_same'],1.)
            close(row['gain_volume']+row['loss_volume'],2*row['replacement']+row['expansion']+row['contraction'])
        out.append(row)

def compare(U,meta,a,b,n,do_depth,out,checks,old_overlap,old_ret=None,trace_ref=None):
    ext=J.extent(np.vstack((a['y'],b['y'])))
    p=ptrait(a,ext);q=ptrait(b,ext);c=np.minimum(p,q);alpha=float(c.sum())
    close(alpha,old_overlap)
    if old_ret is not None:close([a['z'],b['z']],old_ret)
    assert alpha>0
    s=strata(p,q,c)
    fullmass={'all':1.,'gain':float(c[s==1].sum()/alpha),
        'loss':float(c[s==-1].sum()/alpha),'same':float(c[s==0].sum()/alpha)}
    close(sum(fullmass[k] for k in GROUPS[1:]),1.)
    check=dict(**meta,common_trait_mass=alpha,reference_overlap=old_overlap,
       reference_retention=a['z'],target_retention=b['z'],
       **{f'exact_{k}_fraction':v for k,v in fullmass.items()})
    if trace_ref is not None:
        for k in ('gain','loss','same'):
            close(fullmass[k],float(trace_ref['common_density_'+k+'_mass']))
        check['PR253_trace_positive_fraction']=float(trace_ref.common_broadening_mass)
        check['PR253_trace_delta']=float(trace_ref.common_delta_total)
    checks.append(check)
    cdf=np.cumsum(c.ravel())/alpha
    for rep in range(2):
        key=(meta['species'],meta['comparison'],meta['region'],meta['weight'],meta['background'],rep)
        rng=np.random.default_rng(seed(*key))
        u=(np.arange(n)+rng.random(n))/n
        indices=np.minimum(np.searchsorted(cdf,u,side='right'),len(cdf)-1)
        points=[]
        # Duplicated quadrature nodes must retain their multiplicity.
        for j,ix in enumerate(indices):
            k=np.unravel_index(ix,c.shape);z=np.array(k)+ext[0]
            assert c[k]>0
            wa,ea,ra,oa=local(a,z,p[k]);wb,eb,rb,ob=local(b,z,q[k])
            t=dict(stratum=int(s[k]),record_ess=min(ra,rb),observer_ess=min(oa,ob),
                   log_ratio=float(np.log(q[k]/p[k])),full=None,depth16=None)
            if min(ra,rb)>=20 and min(oa,ob)>=10:
                ha=hdr(a['e'],wa,a['adjust']);hb=hdr(b['e'],wb,b['adjust'])
                if ha is not None and hb is not None:t['full']=geometry(U,ha,hb)
                if do_depth:t['depth16']=depth(U,a,b,ea,eb,(*key,j))
            points.append(t)
        summarize(meta,points,n,rep,'full',fullmass,alpha,out)
        if do_depth:summarize(meta,points,n,rep,'depth16',fullmass,alpha,out)
    print('CONDITIONAL_HDR',meta,'common mass',alpha,flush=True)

def self_test():
    from analysis.v5 import part2_unconditioned_niche_phenotype as U
    rng=np.random.default_rng(61212)
    for _ in range(6):
        y=rng.normal(0,.7,(32,3));w=rng.random(32);w/=w.sum()
        e=rng.normal(0,.6,(32,3));u=np.arange(32);fold=u%2
        a=arm(y,e,u,fold,w);ext=J.extent(y);p=ptrait(a,ext)
        # independent direct convolution through existing full lattice
        lo,hi,old=U.G.lattice(y,w)[-1]
        close(lo,ext[0]);close(hi,ext[1]);close(old,p)
        for k in rng.choice(np.flatnonzero(p.ravel()>0),20,replace=False):
            ij=np.unravel_index(k,p.shape);z=np.array(ij)+ext[0]
            v,_,_,_=local(a,z,p[ij])
            h=hdr(e,v);assert h is not None
            direct=U.hdr(e[v>0],v[v>0]/v.sum())
            close(h[0][2],direct[2]);close(h[0][4],direct[4])
            g=geometry(U,h,h);close([g['TV'],g['volume_ratio'],g['replacement']],[0,1,0])
        h=hdr(e,w);b=hdr(e+np.array([20,0,0]),w)
        g=geometry(U,h,b);close([g['TV'],g['volume_ratio'],g['replacement'],g['expansion']],[1,1,1,0])
        i,uid=sample(a,w,rng,np.empty(0,int));j,vid=sample(a,w,rng,uid)
        assert len(i)==len(j)==16 and not np.intersect1d(uid,vid).size
        # Explicit adjusted joint density equals weighted sum of independently
        # smoothed one-record kernels followed by availability multiplication.
        lo,hi=J.extent(e);ext=(lo,hi);f=rng.random(tuple(hi-lo))
        total=np.zeros(f.shape)
        for j in range(len(e)):
            total+=J.smooth(e[j:j+1],w[j:j+1],ext)[0]
        h=hdr(e,w,(f,lo,hi));close(h[0][2],total*f/(total*f).sum())
    print('PASS 120 local kernel/HDR replay cases, identity, pure translation, adjusted density, disjoint depth',flush=True)

def main(mode):
    self_test()
    from analysis.v5 import part2_geographic_conditional_breadth as P
    from analysis.v5 import part2_unconditioned_niche_phenotype as U
    A,D,N,T,F,R,S=P.A,P.D,P.N,P.T,P.F,P.R,P.S
    root=A.ROOT;private=root/'private'
    outdir=root/f'part2_conditional_climate_hdr_{mode}';outdir.mkdir(parents=True,exist_ok=False)
    ac=read(private/'pr218a_reference.zip',SHA_A,'comparison.csv')
    support=read(private/'pr218a_reference.zip',SHA_A,'support.csv')
    key=U.KEY
    ac=ac[ac.space.eq('trait3')].set_index(key+['weight'])
    assert ac.index.is_unique
    db=read(private/'D1_reference.zip',SHA_D,'comparisons.csv')
    db=db.loc[db.comparison.eq('introduced_vs_native')&db.scale.eq('all')].set_index(['species','background','weight'])
    assert len(db)==8 and db.index.is_unique
    cb=read(private/'PR253_continuous.zip',SHA_C,'summary.csv')
    cb=cb.loc[cb.projection.eq('joint')].set_index(['species','background','adjustment'])
    assert len(cb)==10 and cb.index.is_unique
    auth=A.authority_source((private/'authority350.zip').read_bytes())
    wild=pd.read_csv(private/'focal_wild.csv.gz',dtype={'obs_id':str,'user_id':str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild['_cell']=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values('obs_id').drop_duplicates(['taxon_name','range_state','_cell','user_id']).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path('analysis/v4/environment_source_metadata.json'),work=private/'rasters')
    measured=A.load_three_axis(private/'original-measured.csv.gz')
    wild=wild.drop(columns=[k for k in measured if k!='obs_id'],errors='ignore').merge(measured,on='obs_id',how='left',validate='one_to_one')
    total=0;out=[];checks=[]
    for sp,g in wild.groupby('taxon_name',sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,_,x,t=T.cohort(sp,g.sort_values('obs_id',kind='stable'),env,ref_ids)
        n,m=len(sn),len(si);total+=n+m
        assert (n,m)=={'Cirsium arvense':(45875,40577),'Cirsium vulgare':(30560,44077)}[sp]
        f=pd.concat((sn,si),ignore_index=True)
        y=np.vstack(F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float)))
        e,env=D.scale_annual(sn,si,env,x,t)
        names,user=np.unique(f.user_id.astype(str),return_inverse=True)
        fold=np.array([S.M.fold(v) for v in names])[user]
        ni=np.arange(n);ii=np.arange(n,n+m)
        def build(ix,w,r=None,adj=None):
            return arm(y[ix],e[ix],user[ix],fold[ix],w,r,adj)
        def run(meta,ix,jx,weight,nq,depth_flag):
            wa=U.G.weight(user[ix],weight);wb=U.G.weight(user[jx],weight)
            ov=ac.loc[tuple(meta[k] for k in key)+(weight,),'overlap']
            compare(U,dict(**meta,weight=weight,background='none'),build(ix,wa),build(jx,wb),
                    nq,depth_flag,out,checks,ov)
        base=dict(species=sp,comparison='introduced_vs_native',scale='all',region='all',continent='all')
        if mode=='whole':
            for weight in ('record','observer'):
                run(base,ni,ii,weight,64,weight=='observer')
                wa=U.G.weight(user[ni],weight);wb=U.G.weight(user[ii],weight)
                bn=env[env._range.eq('native')];bi=env[env._range.eq('introduced')]
                for bg in D.BACKGROUNDS:
                    nb=D.buffer(bn,g[g.range_state.eq('native')]) if bg=='buffer200km' else bn
                    ib=D.buffer(bi,g[g.range_state.eq('introduced')]) if bg=='buffer200km' else bi
                    xx=nb[['pc0','pc1','pc2']].to_numpy(float);zz=ib[['pc0','pc1','pc2']].to_numpy(float)
                    ext=P.bounds(np.vstack((e,xx,zz)))
                    L0=P.Lattice(e[ni],wa,ext);L1=P.Lattice(e[ii],wb,ext)
                    B0=P.Lattice(xx,nb._area_weight.to_numpy(float),ext).p
                    B1=P.Lattice(zz,ib._area_weight.to_numpy(float),ext).p
                    _,_,f0,f1=D.analog(B0,B1)
                    r0=P.transpose_field(L0,f0);r1=P.transpose_field(L1,f1)
                    old=db.loc[(sp,bg,weight)]
                    assert old.status=='descriptive'
                    cr=cb.loc[(sp,bg,'common_availability')] if weight=='record' else None
                    compare(U,dict(**base,weight=weight,background=bg),
                      build(ni,wa,r0,(f0,*ext)),build(ii,wb,r1,(f1,*ext)),64,False,out,checks,
                      old.background_standardized_trait_overlap,
                      [old.reference_standardization_mass,old.target_standardization_mass],cr)
                    del L0,L1,B0,B1,f0,f1,r0,r1
            split=dict(species=sp,comparison='native_split_observer',scale='all',region='all',continent='all')
            run(split,ni[fold[:n]==0],ni[fold[:n]==1],'observer',64,False)
        else:
            assert mode=='regional'
            roster=support[(support.species==sp)&support.scale.eq('TDWG3')&support.depth16_eligible]
            for z in roster.itertuples(index=False):
                isintro=z.comparison=='introduced_vs_native'
                if isintro:ix=ni;jx=ii[si.tdwg_level3_code.astype(str).eq(z.region)]
                else:
                    assert z.comparison=='native_leave_region_out'
                    mask=sn.tdwg_level3_code.astype(str).eq(z.region).to_numpy()
                    ix=ni[~mask];jx=ni[mask]
                assert (len(ix),len(jx))==(z.reference_records,z.target_records)
                meta=dict(species=sp,comparison=z.comparison,scale=z.scale,region=z.region,continent=z.continent)
                run(meta,ix,jx,'observer',16,True)
        print('COMPLETED',sp,mode,flush=True)
    assert total==161089
    table=pd.DataFrame(out);ck=pd.DataFrame(checks)
    assert len(ck)==(14 if mode=='whole' else 201)
    assert not table.duplicated(key+['weight','background','quadrature_rep','conditional_depth','density_stratum']).any()
    for name,d in [('summary',table),('replay',ck)]:
        assert not set(d)&{'obs_id','user_id','latitude','longitude','siteid','cell_id','trait_coordinate'}
        d.to_csv(outdir/(name+'.csv'),index=False)
    (outdir/'receipt.json').write_text(json.dumps(dict(status='COMPLETE',source=total,mode=mode,aggregate_only=True,
        rows=len(table),comparisons=len(ck),quadrature_replicates=2,nodes=64 if mode=='whole' else 16,
        no_individual_tolerance_or_fitness=True),indent=2)+'\n')

if __name__=='__main__':
    if '--self-test' in sys.argv:self_test()
    else:main(sys.argv[1])
