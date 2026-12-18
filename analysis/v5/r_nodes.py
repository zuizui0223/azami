"""Re-use PR288 source locks and continuous quadrature. Only temporary climate-centre arrays leave Python."""
from analysis.v5.part2_conditional_climate_hypervolume import (GROUPS, J, arm, ptrait, local, seed, close, strata, read, SHA_A, SHA_D, SHA_C, TOL)
from pathlib import Path
import numpy as np
import pandas as pd

def centres(a,w,key):
    # Random permutation followed by equal-mass stratified draws; retains mixture multiplicity.
    r=np.random.default_rng(seed(*key))
    ids=np.flatnonzero(w>0)
    r.shuffle(ids)
    c=np.cumsum(w[ids]); c/=c[-1]
    return a["e"][ids[np.searchsorted(c,(np.arange(512)+r.random(512))/512)]]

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

            if min(ra,rb)>=20 and min(oa,ob)>=10:
                # Centre weighting by PR288 adjoint retention before R smoothing.
                x=centres(a,ea,(*key,j,0));y=centres(b,eb,(*key,j,1))
                out.append(np.column_stack((np.tile([int(meta['species']=='Cirsium vulgare'),
                    {'none':0,'buffer200km':1,'full_WCVP':2}[meta['background']],rep,j,int(s[k])],(512,1)),x,y)))
        if meta['background']=='none':
            for j in range(4):
                x=centres(a,a['w'],(*key,-1-j,0));y=centres(b,b['w'],(*key,-1-j,1))
                out.append(np.column_stack((np.tile([int(meta['species']=='Cirsium vulgare'),0,rep,-1-j,0],(512,1)),x,y)))

def main(mode):

    from analysis.v5 import part2_availability_standardized_niche as D
    from analysis.v5 import part2_unconditioned_niche_phenotype as U
    A,N,T,F,R,S=D.A,D.N,D.T,D.F,D.R,D.S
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
    import analysis.v5.native_pca_env_fullcoverage as full
    from analysis.v4.native_climate_source_archive import choose_url_paths
    def official_urls(key):
        if key=='rsds_mean':
            return [choose_url_paths(key)[0]]*2
        file=f'CHELSA_{key}_1981-2010_V.2.1.tif'
        return [f'https://zhc-c.s3.cloud.switch.ch/chelsa02/chelsa/global/bioclim/{key}/1981-2010/{file}']*2
    full.choose_url_paths=official_urls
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
            for weight in ('record',):
                run(base,ni,ii,weight,64,weight=='observer')
                wa=U.G.weight(user[ni],weight);wb=U.G.weight(user[ii],weight)
                bn=env[env._range.eq('native')];bi=env[env._range.eq('introduced')]
                for bg in D.BACKGROUNDS:
                    nb=D.buffer(bn,g[g.range_state.eq('native')]) if bg=='buffer200km' else bn
                    ib=D.buffer(bi,g[g.range_state.eq('introduced')]) if bg=='buffer200km' else bi
                    xx=nb[['pc0','pc1','pc2']].to_numpy(float);zz=ib[['pc0','pc1','pc2']].to_numpy(float)
                    ext=D.bounds(np.vstack((e,xx,zz)))
                    L0=D.Lattice(e[ni],wa,ext);L1=D.Lattice(e[ii],wb,ext)
                    B0=D.Lattice(xx,nb._area_weight.to_numpy(float),ext).p
                    B1=D.Lattice(zz,ib._area_weight.to_numpy(float),ext).p
                    _,_,f0,f1=D.analog(B0,B1)
                    r0=D.C.adjoint(L0,f0);r1=D.C.adjoint(L1,f1)
                    old=db.loc[(sp,bg,weight)]
                    assert old.status=='descriptive'
                    cr=cb.loc[(sp,bg,'common_availability')] if weight=='record' else None
                    compare(U,dict(**base,weight=weight,background=bg),
                      build(ni,wa,r0,(f0,*ext)),build(ii,wb,r1,(f1,*ext)),64,False,out,checks,
                      old.background_standardized_trait_overlap,
                      [old.reference_standardization_mass,old.target_standardization_mass],cr)
                    del L0,L1,B0,B1,f0,f1,r0,r1

    assert total==161089 and len(checks)==6
    dat=np.vstack(out)
    assert dat.shape[1]==11 and np.isfinite(dat).all()
    np.savetxt(private/'r_nodes.tsv',dat,fmt='%.12g',delimiter='\t')
    print('Verified',total,'records, paired calculations:',len(out))
if __name__=='__main__':main('whole')
