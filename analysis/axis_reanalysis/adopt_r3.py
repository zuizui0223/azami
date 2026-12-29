"""Full observation 5D KDE, aggregate exports only. No geographic aggregation."""
import sys
from axis_join import pair,read_axis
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
    dest=root/'part2_viz';dest.mkdir(exist_ok=True)
    auth=A.authority_source((private/'authority350.zip').read_bytes())
    wild=pd.read_csv(private/'focal_wild.csv.gz',dtype={'obs_id':str,'user_id':str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild['_cell']=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values('obs_id').drop_duplicates(['taxon_name','range_state','_cell','user_id']).obs_id
    assert len(ref_ids)==144178
    ref=wild[wild.obs_id.isin(ref_ids)].copy()
    ref['lat_bin']=np.floor((ref.latitude+90)/5).clip(0,35).astype(int)
    ref['lon_bin']=np.floor((ref.longitude+180)/5).clip(0,71).astype(int)
    counts=ref.groupby(['range_state','lat_bin','lon_bin']).size().rename('records').reset_index()
    assert set(counts.range_state)=={'native','introduced'} and counts.records.sum()==144178
    summary=counts.groupby('range_state').records.sum().rename('reference_records').reset_index()
    summary.to_csv(dest/'map_reference_totals.csv',index=False)
    counts[counts.records>=5].to_csv(dest/'map_range_cells.csv',index=False)
    del ref,counts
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
    # The frozen observation model reads head-count-gated scan columns, not raw medians.
    outline_field='scan_capitulum_outline_aspect_ratio'
    assert outline_field in R.cols() and outline_field in measured.columns
    axis=read_axis(private/'axis')
    from analysis.v5 import v143_part2_raw_full_sequence as core
    from analysis.v5 import v143_part2_raw_observations as raw
    from scipy.ndimage import gaussian_filter
    from scipy.spatial.distance import cdist
    from analysis.v5 import part2_probability_pilot as CP
    totals=[]; rows=[]; maps=[]; refrows=[]
    def cut(a,f):
        v=np.sort(a.ravel())[::-1];return v[np.searchsorted(np.cumsum(v),f*v.sum())]
    def lattice_cover(y0,y1):
        # Original fixed 0.2-unit grid documented in V41 SI. Compare against historical receipt.
        edges=np.arange(-5.1,5.1001,.2)
        def fit(z):
            hist=np.histogramdd(z,bins=[edges]*3)[0]
            s=gaussian_filter(hist,.5/.2,mode='constant');s/=s.sum()
            return s>=cut(s,.95)
        a,b=fit(y0),fit(y1);inter=np.sum(a&b)
        return float(inter/b.sum()),float(inter/a.sum())
    def climate_mc(x,t,seed,M=16384,reps=3):
        rng=np.random.default_rng(seed)
        Z=np.vstack([a[rng.integers(len(a),size=reps*M)]+H*rng.standard_normal((reps*M,5)) for a in (x,t)])
        run=np.arange(len(Z))//M%reps
        f=density(Z,x,np.ones(len(x))/len(x));g=density(Z,t,np.ones(len(t))/len(t))
        prop=(f+g)/2
        ans=[]
        for rep in range(reps):
            keep=run==rep;a=f[keep];b=g[keep];p=prop[keep]
            ans.append(float(np.mean(np.minimum(a/np.mean(a/p),b/np.mean(b/p))/p)))
        return ans
    for sp,g0 in wild.groupby('taxon_name',sort=True):
        g=g0.sort_values('obs_id',kind='stable')
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn0,si0,_,x0,t0=T.cohort(sp,g,env,ref_ids)
        n0,m0=len(sn0),len(si0)
        assert (n0,m0)=={'Cirsium arvense':(45875,40577),'Cirsium vulgare':(30560,44077)}[sp]
        j=0 if sp=='Cirsium arvense' else 1
        # Frozen geographic climate-reference construction, independent of outline eligibility.
        cf=g.dropna(subset=list(A.AXES))
        en,ei=[env[env._range==k] for k in A.RANGES]
        rn,ri=[cf[(cf.range_state==k)&cf.obs_id.isin(ref_ids)] for k in A.RANGES]
        alln,alli=[cf[cf.range_state==k] for k in A.RANGES]
        tr,edges,oldnat,oldinv=N._pca_env_2d(en,ei,rn,ri,return_grid=True)
        np.testing.assert_allclose(1-abs(oldnat-oldinv).sum()/2,core.OLD_D[sp],atol=1e-5)
        nat,inv=core.raw_pca(tr,edges,en,ei,alln,alli)["records"]
        labels=raw.classify(si0,tr,edges,nat)
        assert tuple(int((labels==k).sum()) for k in (0,1,-1))==CP.EXPECTED[sp]
        labs=pd.Series(labels,index=si0.obs_id)
        original_y=np.vstack(F.zscale(sn0[R.cols()].to_numpy(float),si0[R.cols()].to_numpy(float)))
        oldext=K.J.extent(original_y)
        old_p=K.J.smooth(original_y[:n0],np.ones(n0)/n0,oldext)[0]
        old_q=K.J.smooth(original_y[n0:],np.ones(m0)/m0,oldext)[0]
        original_overlap=float(np.minimum(old_p,old_q).sum())
        np.testing.assert_allclose(original_overlap,[.9547719922829536,.9376072353980882][j],atol=1e-9)
        hist_cover=lattice_cover(original_y[:n0],original_y[n0:][labels==1])
        # If the archived lattice cannot be reproduced, do not report this sensitivity as exact.
        match_cover=bool(np.allclose(hist_cover,[(.9998,.880),(.9858,.926)][j],atol=.003,rtol=0))
        print("HISTORICAL_EXTERIOR_GRID",sp,hist_cover,"matched",match_cover,flush=True)
        cols=R.cols();field='scan_capitulum_outline_aspect_ratio'
        a,sn,cn=pair(sn0,sn0.obs_id,axis,field=field)
        b,si,ci=pair(si0,si0.obs_id,axis,field=field)
        n,m=len(sn),len(si)
        assert (n,m)==[(45800,40479),(30494,43989)][j]
        label=si.obs_id.map(labs).to_numpy()
        assert np.isfinite(label).all()
        y=np.vstack(F.zscale(sn[cols].to_numpy(float),si[cols].to_numpy(float)))
        ext=K.J.extent(y)
        def kde(z):return K.J.smooth(z,np.ones(len(z))/len(z),ext)[0]
        p,q=kde(y[:n]),kde(y[n:])
        ov=float(np.minimum(p,q).sum())
        np.testing.assert_allclose(ov,[.956195705871272,.938343510933641][j],atol=1e-9)
        x,t=F.zscale(sn[list(A.AXES)].to_numpy(float),si[list(A.AXES)].to_numpy(float))
        chroma_angle=[p.sum(axis=2),q.sum(axis=2)]
        _,V=np.linalg.eigh(np.cov(x.T,ddof=0))
        Z=np.vstack((x,t))@V[:,-2:][:,::-1]
        bins=[np.arange(np.floor(Z[:,i].min())-2,np.ceil(Z[:,i].max())+2.25,.25) for i in range(2)]
        grids=[]
        for z in (Z[:n],Z[n:]):
            hist=np.histogram2d(z[:,0],z[:,1],bins=bins)[0];gg=gaussian_filter(hist,2);grids.append(gg/gg.sum())
        np.savez_compressed(dest/f'marginal_grids_{j}.npz',floral_native=chroma_angle[0],floral_introduced=chroma_angle[1],
            floral_x=np.arange(ext[0][0],ext[1][0])*K.STEP,floral_y=np.arange(ext[0][1],ext[1][1])*K.STEP,
            climate_native=grids[0],climate_introduced=grids[1],
            climate_x=(bins[0][:-1]+bins[0][1:])/2,climate_y=(bins[1][:-1]+bins[1][1:])/2)
        # Exact same seed algorithm and depth as historical floral holdout comparison.
        rng=np.random.default_rng(20261222+j);depth=min(n//2,m)
        for k in range(24):
            order=rng.permutation(n);aa=order[:depth];bb=order[depth:2*depth];ii=rng.choice(m,depth,replace=False)
            ka,kb,ki=kde(y[aa]),kde(y[bb]),kde(y[n+ii])
            refrows.append(dict(species=sp,kind="equal_depth_random_split",rep=k,n_reference=depth,n_comparison=depth,native_native_overlap=float(np.minimum(ka,kb).sum()),native_introduced_overlap=float(np.minimum(ka,ki).sum())))
        regions=(np.floor((sn.latitude.to_numpy()+90)/20).astype(int)*100+np.floor((sn.longitude.to_numpy()+180)/20).astype(int))
        for k,reg in enumerate(np.unique(regions)):
            aa=regions==reg;bb=~aa
            if aa.sum()<20 or bb.sum()<20 or sn.loc[aa,'user_id'].nunique()<10:continue
            refrows.append(dict(species=sp,kind="native_geographic_holdout",rep=k,n_reference=int(bb.sum()),n_comparison=int(aa.sum()),native_native_overlap=float(np.minimum(kde(y[:n][aa]),kde(y[:n][bb])).sum())))
        c,v=lattice_cover(y[:n],y[n:][label==1])
        row=dict(species=sp,native=n,introduced=m,historical_native=n0,historical_introduced=m0,floral_overlap=ov,old_floral_overlap=original_overlap,
            outside_core=int((label==1).sum()),outside_grid=int((label==-1).sum()),historical_grid_reproduced=match_cover,grid_exterior_in_native=c,grid_native_in_exterior=v)
        # 3D annual climate PC lattice, identical native-scaled unit SD transformation.
        e,_=D.scale_annual(sn,si,env,x,t)
        ce=K.J.extent(e); cp=K.J.smooth(e[:n],np.ones(n)/n,ce)[0];cq=K.J.smooth(e[n:],np.ones(m)/m,ce)[0]
        row["annual3_overlap"]=float(np.minimum(cp,cq).sum())
        print("R3_FLORAL",row,flush=True)
        # Persist floral outputs before the costlier 5D integration. Only aggregated files.
        rows.append(row);pd.DataFrame(rows).to_csv(dest/"r3_summary.csv",index=False)
        pd.DataFrame(refrows).to_csv(dest/"r3_holdouts.csv",index=False)
        for state,f in (("native",sn),("introduced",si)):
            cells=f.assign(lat_bin=np.floor((f.latitude+90)/5).clip(0,35).astype(int),lon_bin=np.floor((f.longitude+180)/5).clip(0,71).astype(int)).groupby(["lat_bin","lon_bin"]).size().rename("records").reset_index()
            assert cells.records.sum()==len(f)
            cells=cells[cells.records>=5].copy();cells.insert(0,"species",sp);cells.insert(1,"range_state",state);maps.append(cells)
            totals.append(dict(species=sp,range_state=state,observations=len(f),mapped_observations=int(cells.records.sum())))
        pd.concat(maps,ignore_index=True).to_csv(dest/"focal_range_cells_5deg.csv",index=False)
        pd.DataFrame(totals).to_csv(dest/"focal_range_totals.csv",index=False)
        r=climate_mc(x,t,20261219+n0)
        row.update(annual5_overlap=float(np.mean(r)),annual5_mc_lo=min(r),annual5_mc_hi=max(r))
        print("R3_FINAL",row,flush=True)
        pd.DataFrame(rows).to_csv(dest/"r3_summary.csv",index=False)
    assert sum(r["native"]+r["introduced"] for r in rows)==160762
    print("PASS fixed R3 cohorts, all figure marginals, native holdouts and annual climate integration",flush=True)
if __name__=="__main__":main()
