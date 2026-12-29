"""R3 full native/introduced photo cohort and exact adopted density/holdout estimands.
Four arms: historical v51, matched old and all-new, full all-new primary.
"""
import argparse,json,sys,hashlib
from pathlib import Path
import numpy as np,pandas as pd
from scipy.ndimage import gaussian_filter
D=Path(__file__).resolve().parent
for p in (D.parent/'orientation_production',D.parent/'axis_reanalysis'):sys.path.insert(0,str(p))
from production import unseal
from adopt_r3 import density,H

def climate_mc(x,t,seed,M=16384,reps=3):
    rng=np.random.default_rng(seed)
    Z=np.vstack([a[rng.integers(len(a),size=reps*M)]+H*rng.standard_normal((reps*M,5)) for a in (x,t)])
    run=np.arange(len(Z))//M%reps
    f=density(Z,x,np.ones(len(x))/len(x));g=density(Z,t,np.ones(len(t))/len(t))
    prop=(f+g)/2;ans=[]
    for rep in range(reps):
        keep=run==rep;a=f[keep];b=g[keep];p=prop[keep]
        ans.append(float(np.mean(np.minimum(a/np.mean(a/p),b/np.mean(b/p))/p)))
    return ans

def main():
    p=argparse.ArgumentParser()
    for k in ('source','angle','out'):p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--species',choices=['arvense','vulgare'],required=True);a=p.parse_args()
    from analysis.v5 import part2_availability_standardized_niche as M
    from analysis.v5 import part2_conditional_climate_hypervolume as K
    from analysis.v5 import v143_part2_raw_full_sequence as core
    A,F,R=M.A,M.F,M.R;cols=R.cols()
    d=unseal(a.source/'focal-source.aesgcm','orientation-all-focal-source-v1',{'obs_id':str,'user_id':str})
    assert len(d)==297622
    d=d[d.taxon_name=='Cirsium '+a.species].sort_values('obs_id',kind='stable').copy()
    q=unseal(a.angle/'three-new.aesgcm','azami-all-three-new-v1',{'obs_id':str})
    newcols=['new_chroma','new_angle','new_outline']
    d=d.join(q.set_index('obs_id')[newcols],on='obs_id',validate='one_to_one')
    assert d.obs_id.is_unique
    old=d.prior_v51.eq(True)
    new=np.isfinite(d[list(A.AXES)+['latitude','longitude']+newcols].to_numpy(float)).all(1)&d.new_angle.between(0,180)&d.new_chroma.ge(0)&d.new_outline.gt(0)
    arms={'prior_v51':d[old].copy(),'paired_old':d[old&new].copy(),'paired_new':d[old&new].copy(),'full_new':d[new].copy()}
    for key in ('paired_new','full_new'):arms[key][cols]=arms[key][newcols].to_numpy()
    assert arms['paired_old'].obs_id.equals(arms['paired_new'].obs_id)
    assert arms['paired_old'].drop(columns=cols).equals(arms['paired_new'].drop(columns=cols))
    j=0 if a.species=='arvense' else 1;sp='Cirsium '+a.species
    seed=20261219+core.COUNTS[sp][0];cache={};summary=[];holdouts=[];maps=[];a.out.mkdir(parents=True,exist_ok=True)
    for arm,g in arms.items():
        dest=a.out/arm;dest.mkdir(exist_ok=True)
        sn,si=[g[g.range_state==state] for state in A.RANGES];n,m=len(sn),len(si)
        assert n>=20 and m>=20
        y=np.vstack(F.zscale(sn[cols].to_numpy(float),si[cols].to_numpy(float)))
        ext=K.J.extent(y)
        def kde(z):return K.J.smooth(z,np.ones(len(z))/len(z),ext)[0]
        p,q=kde(y[:n]),kde(y[n:]);ov=float(np.minimum(p,q).sum())
        if arm=='prior_v51':
            assert (n,m)==[(45800,40479),(30494,43989)][j]
            np.testing.assert_allclose(ov,[.956195705871272,.938343510933641][j],atol=1e-9)
        x,t=F.zscale(sn[list(A.AXES)].to_numpy(float),si[list(A.AXES)].to_numpy(float))
        # Exact same native-scaled PC projection and fixed bandwidth as v51.
        pc0,pc1,_=M.U.pca3(x,t)
        pc=np.vstack([pc0,pc1]);ce=K.J.extent(pc)
        cp=K.J.smooth(pc[:n],np.ones(n)/n,ce)[0];cq=K.J.smooth(pc[n:],np.ones(m)/m,ce)[0]
        row=dict(species=sp,arm=arm,native=n,introduced=m,floral_overlap=ov,annual3_overlap=float(np.minimum(cp,cq).sum()),outside_core=int((si.climate_label==1).sum()),outside_grid=int((si.climate_label==-1).sum()))
        # Fixed historical 0.2-unit lattice: paired comparable floral support.
        extmask=si.climate_label.eq(1).to_numpy()
        if extmask.any():
            edges=np.arange(-5.1,5.1001,.2)
            def hdrgrid(z):
                h=np.histogramdd(z,bins=[edges]*3)[0]
                if h.sum()==0:return None
                h=gaussian_filter(h,.5/.2,mode='constant');h/=h.sum()
                vals=np.sort(h.ravel())[::-1]
                return h>=vals[np.searchsorted(np.cumsum(vals),.95*vals.sum())]
            h0,h1=hdrgrid(y[:n]),hdrgrid(y[n:][extmask])
            if h0 is not None and h1 is not None:
                inter=int((h0&h1).sum())
                row.update(grid_exterior_in_native=float(inter/h1.sum()),grid_native_in_exterior=float(inter/h0.sum()))
        print('R3_FLORAL',row,flush=True)
        # Marginal grids for F5: projected data, not full overlap.
        _,V=np.linalg.eigh(np.cov(x.T,ddof=0));Z=np.vstack((x,t))@V[:,-2:][:,::-1]
        bins=[np.arange(np.floor(Z[:,i].min())-2,np.ceil(Z[:,i].max())+2.25,.25) for i in range(2)]
        grids=[]
        for z in (Z[:n],Z[n:]):
            hist=np.histogram2d(z[:,0],z[:,1],bins=bins)[0];gg=gaussian_filter(hist,2);grids.append(gg/gg.sum())
        np.savez_compressed(dest/f'marginal_grids_{j}.npz',floral_native=p.sum(axis=2),floral_introduced=q.sum(axis=2),floral_x=np.arange(ext[0][0],ext[1][0])*K.STEP,floral_y=np.arange(ext[0][1],ext[1][1])*K.STEP,climate_native=grids[0],climate_introduced=grids[1],climate_x=(bins[0][:-1]+bins[0][1:])/2,climate_y=(bins[1][:-1]+bins[1][1:])/2)
        rng=np.random.default_rng(20261222+j);depth=min(n//2,m)
        for k in range(24):
            order=rng.permutation(n);aa=order[:depth];bb=order[depth:2*depth];ii=rng.choice(m,depth,replace=False)
            ka,kb,ki=kde(y[aa]),kde(y[bb]),kde(y[n+ii])
            holdouts.append(dict(species=sp,arm=arm,kind='equal_depth_random_split',rep=k,n_reference=depth,n_comparison=depth,native_native_overlap=float(np.minimum(ka,kb).sum()),native_introduced_overlap=float(np.minimum(ka,ki).sum())))
        regs=np.floor((sn.latitude.to_numpy()+90)/20).astype(int)*100+np.floor((sn.longitude.to_numpy()+180)/20).astype(int)
        for k,reg in enumerate(np.unique(regs)):
            aa=regs==reg;bb=~aa
            if aa.sum()<20 or bb.sum()<20 or sn.loc[aa,'user_id'].nunique()<10:continue
            holdouts.append(dict(species=sp,arm=arm,kind='native_geographic_holdout',rep=k,n_reference=int(bb.sum()),n_comparison=int(aa.sum()),native_native_overlap=float(np.minimum(kde(y[:n][aa]),kde(y[:n][bb])).sum())))
        for state,f in zip(A.RANGES,(sn,si),strict=True):
            cell=f.assign(lat_bin=np.floor((f.latitude+90)/5).clip(0,35).astype(int),lon_bin=np.floor((f.longitude+180)/5).clip(0,71).astype(int)).groupby(['lat_bin','lon_bin']).size().rename('records').reset_index()
            assert cell.records.sum()==len(f)
            cell=cell[cell.records>=5].copy();cell.insert(0,'species',sp);cell.insert(1,'range_state',state);cell.insert(2,'arm',arm);maps.append(cell)
        summary.append(row);pd.DataFrame(summary).to_csv(a.out/'r3_summary.csv',index=False);pd.DataFrame(holdouts).to_csv(a.out/'r3_holdouts.csv',index=False)
        key=hashlib.sha256(('|'.join(sn.obs_id)+'||'+'|'.join(si.obs_id)).encode()).hexdigest()
        if key not in cache:cache[key]=climate_mc(x,t,seed)
        r=cache[key];row.update(annual5_overlap=float(np.mean(r)),annual5_mc_lo=min(r),annual5_mc_hi=max(r))
        pd.DataFrame(summary).to_csv(a.out/'r3_summary.csv',index=False);print('R3_FINAL',row,flush=True)
    pd.concat(maps,ignore_index=True).to_csv(a.out/'focal_range_cells_5deg.csv',index=False)
    print('PASS full and paired R3 estimates',flush=True)
if __name__=='__main__':main()
