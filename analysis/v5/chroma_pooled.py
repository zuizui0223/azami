import os
from pathlib import Path
from types import SimpleNamespace
import pandas as pd,numpy as np
from analysis.v5 import part2_availability_standardized_niche as D, part2_coordinate_trait_inventory as inv
from analysis.v4 import native_introduced_opportunity as src
A,N=D.A,D.N

def restored_joint(args, inv, source):
    """Reuse the authenticated observer-free coordinate/trait inventory loaders."""
    metadata_key = os.environ.get("AZAMI_METADATA_KEY", "")
    measurement_key = os.environ.get("AZAMI_MEASUREMENTS_KEY", "")
    if len(metadata_key) != 64 or len(measurement_key) != 64:
        raise ValueError("Required authenticated original-source keys unavailable")
    clear = source.decrypt_checked(args.original.read_bytes(), metadata_key, source.ORIGINAL_SEALED_SHA, source.ORIGINAL_SHA, source.ORIGINAL_AAD)
    photos, inconsistencies = inv.checked_photos(clear, source)
    del clear, metadata_key
    authority = source.authority_source(args.authority.read_bytes())
    roster = source.source_roster(photos, authority)
    del photos, authority
    focal = roster.loc[roster.taxon_name.isin(SPECIES)].copy()
    del roster
    clear = source.decrypt_checked(args.measurements.read_bytes(), measurement_key, source.MEASUREMENT_SEALED_SHA, source.MEASUREMENT_SHA, source.MEASUREMENT_AAD)
    measured = inv.checked_measurements(clear)
    del clear, measurement_key
    focal = focal.merge(measured, on="obs_id", how="left", validate="one_to_one", indicator=True, sort=False)
    del measured
    focal["has_measurement"] = focal.pop("_merge").eq("both")
    focal = inv.add_validity(focal)
    wild = focal.loc[focal.eligibility_reason.isin(["include", "range_introduced"])].copy()
    del focal
    if len(wild) != 297622 or "user_id" in wild or not wild.obs_id.is_unique:
        raise ValueError("Original observer-free wild cohort changed")
    wild["range_state"] = np.where(wild.native_primary, "native", "introduced")
    return wild

def grouping(frame):
    x=np.floor((frame.longitude.to_numpy(float)+180)*10000+.5).astype('int64')
    y=np.floor((frame.latitude.to_numpy(float)+90)*10000+.5).astype('int64')
    code=sum((((x>>k)&1)<<(2*k))+(((y>>k)&1)<<(2*k+1)) for k in range(22))
    order=np.lexsort((frame.obs_id.astype(str).to_numpy(),code))
    return np.argsort(order)*(len(frame)//10)//len(frame)

if __name__=='__main__':
    base=Path('work/submission/private')
    args=SimpleNamespace(original=base/'original.zip.enc',measurements=base/'measurements.zip.enc',authority=base/'authority.zip')
    auth=src.authority_source(args.authority.read_bytes())
    SPECIES=['Cirsium arvense','Cirsium vulgare']
    wild=restored_joint(args,inv,src)
    land=A.background_mesh(auth)
    from analysis.v5 import native_pca_env_fullcoverage as climate
    paths=climate.choose_url_paths
    def sources(key):
        p=paths(key)
        return list(dict.fromkeys(p+[p[0].replace("os.unil.","os.zhdk."),p[1].replace("os.zhdk.","os.unil.")]))
    climate.choose_url_paths=sources
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path('analysis/v4/environment_source_metadata.json'),work=base/'rasters')
    rows=[];group=[]
    for sp,g in wild.groupby('taxon_name'):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        n,i=[g[g.joint_valid & g.range_state.eq(k)].sort_values('obs_id') for k in ['native','introduced']]
        assert [len(n),len(i)]=={'Cirsium arvense':[45875,40577],'Cirsium vulgare':[30560,44077]}[sp]
        x=n[list(A.AXES)].to_numpy(float);t=i[list(A.AXES)].to_numpy(float)
        mu=x.mean(0);sd=x.std(0)
        e,env=D.scale_annual(n,i,env,(x-mu)/sd,(t-mu)/sd)
        cut=n.corolla_lab_chroma_median.quantile(.8)
        for bg in D.BACKGROUNDS:
            p=[]
            for arm in ['native','introduced']:
                h=env[env._range.eq(arm)]
                if bg=='buffer200km':h=D.buffer(h,g[g.range_state.eq(arm)])
                p.append(h)
            coords=[h[['pc0','pc1','pc2']].to_numpy(float) for h in p]
            extent=D.bounds(np.vstack([e]+coords))
            B=[D.Lattice(v,h._area_weight.to_numpy(float),extent).p for v,h in zip(coords,p)]
            factors=D.analog(*B)[2:]
            L=[D.Lattice(v,np.ones(len(v)),extent) for v in (e[:len(n)],e[len(n):])]
            mass=[l.p*z/(l.p*z).sum() for l,z in zip(L,factors)]
            shared=np.minimum(*mass)
            a=np.sort(L[0].p.ravel())[::-1];c=a.cumsum()
            lo,hi=[a[np.searchsorted(c,q)] for q in (.5,.95)]
            bands=np.where(L[0].p>=lo,0,np.where(L[0].p>=hi,1,2))
            for arm,frame,l,z,m in zip(['native','introduced'],[n,i],L,factors,mass):
                high=(frame.corolla_lab_chroma_median.to_numpy()>cut)
                grp=grouping(frame)
                count=np.bincount(grp)
                assert count.min()>=10
                out=pd.DataFrame(dict(count=count))
                for k in range(3):
                    ratio=z*np.divide(shared,m,out=np.zeros_like(m),where=m>0)*(bands==k)
                    w=l.w*D.C.adjoint(l,ratio);w/=w.sum()
                    out['w'+str(k)]=np.bincount(grp,weights=w)
                    rows.append([sp,bg,arm,k,cut,w@high,1/(w@w)])
                out['species']=sp;out['background']=bg;out['arm']=arm
                group.append(out)
    pd.DataFrame(rows,columns='species background arm zone cut high ess'.split()).to_csv('baseline.csv',index=False)
    pd.concat(group).to_csv('pooled.csv',index=False)
