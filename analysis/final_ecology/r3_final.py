"""Paired whole-range R3 using original frozen cohort and original 3D KDE."""
from pathlib import Path
import numpy as np,pandas as pd
from final_bridge import read_final,pair_final
import json,argparse
def main(new_path,out):
    from analysis.v5 import part2_availability_standardized_niche as D
    from analysis.v5 import part2_conditional_climate_hypervolume as K
    A,N,T,F,R,S=D.A,D.N,D.T,D.F,D.R,D.S
    root=A.ROOT;private=root/'private'
    dest=out;dest.mkdir(parents=True,exist_ok=False)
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

    new=read_final(new_path)
    rows=[];coverage=[]
    def cut(a):
        s=np.sort(a.ravel())[::-1]
        return s[np.searchsorted(np.cumsum(s),.95*s.sum())]
    def fit(sn,si):
        n,m=len(sn),len(si)
        y=np.vstack(F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float)))
        ext=K.J.extent(y)
        p=K.J.smooth(y[:n],np.ones(n)/n,ext)[0]
        q=K.J.smooth(y[n:],np.ones(m)/m,ext)[0]
        a,b=p>=cut(p),q>=cut(q)
        shared=(a&b).sum()
        return dict(native=n,introduced=m,floral_overlap=float(np.minimum(p,q).sum()),introduced_mass_in_native_HDR=float(q[a].sum()),native_mass_in_introduced_HDR=float(p[b].sum()),introduced_shared_HDR_volume=float(shared/b.sum()),native_shared_HDR_volume=float(shared/a.sum()))
    # GEB v32 reference: common native+introduced floral lattice within each arm.
    # Aggregate summary only; 20-degree region identifiers never exported.
    def reference(sp,label,a,b):
        n,m=len(a),len(b)
        y=np.vstack(F.zscale(a[R.cols()].to_numpy(float),b[R.cols()].to_numpy(float)))
        ext=K.J.extent(y)
        def kde(z):return K.J.smooth(z,np.ones(len(z))/len(z),ext)[0]
        def overlap(u,v):return float(np.minimum(kde(u),kde(v)).sum())
        lab=(np.floor((a.latitude.to_numpy()+90)/20).astype(int)*100+
             np.floor((a.longitude.to_numpy()+180)/20).astype(int))
        reg=[]
        for k in np.unique(lab):
            h=lab==k
            if h.sum()<20 or (~h).sum()<20 or a.loc[h,'user_id'].nunique()<10:continue
            reg.append(overlap(y[:n][h],y[:n][~h]))
        rng=np.random.default_rng(20261222+int(sp=='Cirsium vulgare'))
        depth=min(n//2,m)
        nn=[];ni=[]
        for _ in range(24):
            order=rng.permutation(n);i=rng.choice(m,depth,replace=False)
            nn.append(overlap(y[order[:depth]],y[order[depth:2*depth]]))
            ni.append(overlap(y[order[:depth]],y[n+i]))
        summary=lambda v:dict(min=float(np.min(v)),median=float(np.median(v)),max=float(np.max(v)))
        return dict(species=sp,cohort=label,holdout_blocks=len(reg),
                    **{"holdout_"+k:v for k,v in summary(reg).items()},
                    equal_depth=depth,**{"native_split_"+k:v for k,v in summary(nn).items()},
                    **{"introduced_split_"+k:v for k,v in summary(ni).items()})
    # GEB v19 raw five-variable climate KDE, same native SD scaling, bandwidth,
    # stratified equal-mixture integration and 98,304 total proposal points.
    def climate(sp,a,b):
        from scipy.spatial.distance import cdist
        x=a[list(A.AXES)].to_numpy(float);t=b[list(A.AXES)].to_numpy(float)
        mu=x.mean(0);sd=x.std(0)
        assert len(mu)==5 and np.isfinite(sd).all() and (sd>0).all()
        x,t=(x-mu)/sd,(t-mu)/sd
        rng=np.random.default_rng(20261219+len(x))
        M=16384;H=.5
        z=np.vstack([g[rng.integers(len(g),size=3*M)]+H*rng.standard_normal((3*M,5)) for g in (x,t)])
        def density(q,g):
            size=max(8,min(512,6000000//len(g)))
            ans=[]
            for lo in range(0,len(q),size):
                d=cdist(q[lo:lo+size],g,"sqeuclidean")
                d*=-.5/H**2;np.exp(d,out=d)
                ans.append(d.mean(axis=1))
            return np.concatenate(ans)/(np.sqrt(2*np.pi)*H)**5
        p,q=density(z,x),density(z,t);mix=(p+q)/2
        assert (mix>0).all()
        batches=np.arange(len(z))//M%3
        ans=[]
        for rep in (-1,0,1,2):
            keep=np.ones(len(z),bool) if rep<0 else batches==rep
            h=mix[keep];v=p[keep];w=q[keep];m0=(v/h).mean();m1=(w/h).mean()
            ans.append(dict(species=sp,cohort="common_matched",rep=rep,native=len(x),introduced=len(t),
                       climate_overlap=float(np.mean(np.minimum(v/m0,w/m1)/h)),native_mass=float(m0),introduced_mass=float(m1)))
        return ans
    references=[];climates=[]
    for sp,g in wild.groupby('taxon_name',sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,lab,x,t=T.cohort(sp,g.sort_values('obs_id',kind='stable'),env,ref_ids)
        n,m=len(sn),len(si)
        assert (n,m)=={'Cirsium arvense':(45875,40577),'Cirsium vulgare':(30560,44077)}[sp]
        si=si.assign(_exterior=lab==1)
        base=fit(sn,si)
        assert abs(base["floral_overlap"]-{'Cirsium arvense':.955,'Cirsium vulgare':.938}[sp])<.002
        rows.append(dict(species=sp,cohort="original_full",scope="whole_range",**base))
        rows.append(dict(species=sp,cohort="original_full",scope="native_climate_core_exterior",**fit(sn,si[si._exterior])))
        on,shn,nn,cn=pair_final(sn,new,R.cols(),["taxon_name"])
        oi,shi,ni,ci=pair_final(si,new,R.cols(),["taxon_name"])
        coverage.extend([dict(species=sp,range="native",**cn),dict(species=sp,range="introduced",**ci)])
        for label,a,b in [("original_matched",on,oi),("outline_only_matched",shn,shi),("final_matched",nn,ni)]:
            rows.append(dict(species=sp,cohort=label,scope="whole_range",**fit(a,b)))
            rows.append(dict(species=sp,cohort=label,scope="native_climate_core_exterior",**fit(a,b[b._exterior])))
        pd.DataFrame(rows).to_csv(dest/"r3_paired_exterior.csv",index=False)
        pd.DataFrame(coverage).to_csv(dest/"coverage.csv",index=False)
        print("R3",sp,"paired overlap complete",flush=True)
        for label,a,b in [("original_matched",on,oi),("outline_only_matched",shn,shi),("final_matched",nn,ni)]:
            references.append(reference(sp,label,a,b))
        pd.DataFrame(references).to_csv(dest/"native_reference.csv",index=False)
        climates.extend(climate(sp,on,oi))
        pd.DataFrame(climates).to_csv(dest/"climate_matched.csv",index=False)
        print("R3",sp,"reference and matched climate complete",flush=True)
        print(pd.DataFrame(rows).query("species == @sp").to_string(index=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--new",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();main(a.new,a.out)
