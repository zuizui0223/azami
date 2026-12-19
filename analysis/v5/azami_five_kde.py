"""Full observation 5D KDE, aggregate exports only. No geographic aggregation."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
H=.5
def density(z,x,w):
    ans=[]
    for lo in range(0,len(z),max(8,min(512,6000000//len(x)))):
        q=z[lo:lo+max(8,min(512,6000000//len(x)))]
        a=cdist(q,x,'sqeuclidean')
        a*=-.5/H**2
        np.exp(a,out=a)
        ans.append(a@w)
    return np.concatenate(ans)/(np.sqrt(2*np.pi)*H)**x.shape[1]

def hdr(f,proposal):
    # Self-normalized importance weights set the mass cutoff, not the volume.
    w=f/proposal[:,None]
    mass=w.sum(0)
    assert np.all(mass>0)
    k=np.argsort(-f,axis=0)
    acc=np.take_along_axis(w,k,axis=0).cumsum(0)
    pos=(acc>=.95*mass).argmax(0)
    level=f[k[pos,np.arange(len(pos))],np.arange(len(pos))]
    vol=((f>=level)/proposal[:,None]).mean(0)
    return vol,mass**2/(w*w).sum(0),mass/len(w)

def test():
    from scipy.stats import chi2
    from scipy.special import gamma
    z=np.random.default_rng(19).normal(size=(50000,5))*H
    f=density(z,np.zeros((1,5)),np.ones((1,1)))
    v,e,m=hdr(f,f[:,0])
    np.testing.assert_allclose(v,np.pi**2.5/gamma(3.5)*(H*np.sqrt(chi2.ppf(.95,5)))**5,rtol=.05)
    np.testing.assert_allclose(m,1.)
    print("Gaussian volume and mass pass")

def main():
    from analysis.v5 import part2_availability_standardized_niche as D
    from analysis.v5 import part2_conditional_climate_hypervolume as K
    A,N,T,F,R,S=D.A,D.N,D.T,D.F,D.R,D.S
    root=A.ROOT;private=root/'private'
    dest=root/'five';dest.mkdir(exist_ok=True)
    auth=A.authority_source((private/'authority350.zip').read_bytes())
    wild=pd.read_csv(private/'focal_wild.csv.gz',dtype={'obs_id':str,'user_id':str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild['_cell']=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values('obs_id').drop_duplicates(['taxon_name','range_state','_cell','user_id']).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    import analysis.v5.native_pca_env_fullcoverage as full
    from analysis.v4.native_climate_source_archive import choose_url_paths
    def official_urls(key):
        if key=='rsds_mean':
            return [choose_url_paths(key)[0]]*2
        file=f'CHELSA_{key}_1981-2010_V.2.1.tif'
        return [f'https://zhc-c.s3.cloud.switch.ch/chelsa02/chelsa/global/bioclim/{key}/1981-2010/{file}']*2
    full.choose_url_paths=official_urls

    wild,land,receipt=full.apply_original_five_CHELSA(wild,land,source_meta=Path('analysis/v4/environment_source_metadata.json'),work=private/'rasters')
    for k,v in receipt.items():print("VERIFIED",k,v["source_SHA256"])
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

        axis=list(A.AXES)
        print('cohort',sp,n,m,axis,flush=True)
        X=np.vstack((x,t))
        np.testing.assert_allclose(X,(f[axis].to_numpy(float)-sn[axis].to_numpy(float).mean(0))/sn[axis].to_numpy(float).std(0),atol=1e-7)
        eig,V=np.linalg.eigh(np.cov(x.T,ddof=0))
        rec=(V[:,-3:]**2)@eig[-3:]
        print('PCA3 variance retained',sp,rec,rec.mean())
        for name,r in zip(axis,rec):checks.append(dict(species=sp,axis=name,retained=r))
        arms=[K.arm(y[j],X[j],user[j],fold[j],np.ones(len(j))) for j in (ni,ii)]
        ext=K.J.extent(y)
        p,q=[K.ptrait(a,ext) for a in arms]
        c=np.minimum(p,q);cdf=np.cumsum(c.ravel())/c.sum()
        weights=[[],[]];sign=[]
        for rep in range(2):
            rng=np.random.default_rng(K.seed(sp,'introduced_vs_native','all','record','none',rep))
            for ix in np.searchsorted(cdf,(np.arange(64)+rng.random(64))/64,side='right'):
                j=np.unravel_index(ix,c.shape); z=np.array(j)+ext[0]
                pair=[K.local(a,z,v[j]) for a,v in zip(arms,[p,q])]
                if min(o[2] for o in pair)>=20 and min(o[3] for o in pair)>=10:
                    for i,o in enumerate(pair):weights[i].append(o[0]/o[0].sum())
                    sign.append(q[j]>p[j])
        print('supported',len(sign),c.sum())
        assert len(sign)==(128 if n==45875 else 126)
        ws=[np.column_stack([a['w']]+w) for a,w in zip(arms,weights)]
        # Reuse densities across all 128 quadrature nodes and backgrounds.
        rng=np.random.default_rng(20261219+n)
        M=16384
        Z=np.vstack([a['e'][rng.integers(len(a['e']),size=3*M)]+H*rng.standard_normal((3*M,5)) for a in arms])
        runs=np.arange(len(Z))//M%3
        fs=[density(Z,a['e'],w) for a,w in zip(arms,ws)]
        prop=(fs[0][:,0]+fs[1][:,0])/2
        assert np.all(prop>0)
        for bg in ['raw','buffer200km','full_WCVP']:
            if bg=='raw':ad=[np.ones(len(Z))]*2
            else:
                bs=[]
                for state in ['native','introduced']:
                    land0=env[env._range.eq(state)]
                    if bg=='buffer200km':land0=D.buffer(land0,g[g.range_state.eq(state)])
                    bx=(land0[axis].to_numpy(float)-sn[axis].to_numpy(float).mean(0))/sn[axis].to_numpy(float).std(0)
                    bw=land0._area_weight.to_numpy(float)
                    print('background',sp,bg,state,len(bx),flush=True)
                    bs.append(density(Z,bx,bw/bw.sum()))
                _,_,an,ai=D.analog(*bs);ad=[an,ai]
            for rep in [-1,0,1,2]:
                keep=np.ones(len(Z),bool) if rep<0 else runs==rep
                mix=prop[keep]
                val=[h[keep]*a[keep,None] for h,a in zip(fs,ad)]
                (v0,e0,m0),(v1,e1,m1)=[hdr(v,mix) for v in val]
                vr=v1/v0
                r=vr[1:]
                overlap=np.minimum(val[0][:,0]/m0[0],val[1][:,0]/m1[0])/mix
                row=dict(species=sp,bg=bg,rep=rep,overlap=overlap.mean(),pooled=vr[0],mean=r.mean(),median=np.median(r),above=int((r>1).sum()),nodes=len(r),min_ess=min(e0.min(),e1.min()),p10ess=np.percentile(np.minimum(e0,e1),10),native_mass=m0[0],intro_mass=m1[0],gain=r[sign].mean(),loss=r[~np.array(sign)].mean())
                out.append(row)
                print('FIVE',','.join(f'{k}={v:.6g}' if isinstance(v,float) else f'{k}={v}' for k,v in row.items()),flush=True)
    assert total==161089 and len(out)==24
    pd.DataFrame(out).to_csv(dest/'summary.csv',index=False)
    pd.DataFrame(checks).to_csv(dest/'axes.csv',index=False)
if __name__=='__main__':
    test()
    if '--self-test' not in sys.argv:main()
