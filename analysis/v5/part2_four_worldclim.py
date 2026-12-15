"""Independent WorldClim sensitivity. No CHELSA or RF common-fold gate."""
import numpy as np
import pandas as pd
from analysis.v5 import part2_native_repertoire_breadth as B
from analysis.v5 import part2_distribution_forest_transfer as F
from analysis.v5 import part2_rf_driver_screen as D
from analysis.v5 import part2_seasonal_climate_clock as C
from analysis.v5.part2_regional_thermal_hv import partition
from analysis.v5.part2_four_arm import ROOT, collect

CUTS = dict(arvense=[[18.52592658996582,59],[21.54574966430664,74]],
            vulgare=[[18.074249267578125,56],[21.5935001373291,72]])

def run():
    out=ROOT/'regional_thermal_hv'
    out.mkdir(exist_ok=True)
    wild=pd.read_csv(ROOT/'private/focal_wild.csv.gz',dtype={'obs_id':str,'user_id':str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    m=B.A.load_three_axis(ROOT/'private/original-measured.csv.gz')
    counts=[]
    for sp in ('vulgare','arvense'):
        f=wild.loc[wild.taxon_name=='Cirsium '+sp].copy()
        f=f.drop(columns=[k for k in m if k!='obs_id'],errors='ignore').merge(m,on='obs_id',how='left',validate='one_to_one')
        raw=len(f)
        ok=np.isfinite(f[list(F.COLS)].to_numpy(float)).all(1)&f[F.COLS[0]].between(0,180).to_numpy()
        f=f.loc[ok].sort_values('obs_id').reset_index(drop=True)
        users=f.user_id.astype(str).to_numpy()
        n=f.range_state.eq('native').to_numpy()
        ii=np.flatnonzero(f.range_state.eq('introduced').to_numpy())
        groups,_,_=partition(sp,'introduced',ii,f,users)
        na=np.zeros(len(f),bool)
        na[groups['I001']]=True
        assert np.median(f.longitude.to_numpy()[na])<-50 and np.median(f.latitude.to_numpy()[na])>20
        climate,month,valid,_=C.build_climate(f)
        keep=valid & (n|na)
        counts.append(dict(species=sp,wild=raw,trait_complete=len(f),native=int(n.sum()),
                           NA=int(na.sum()),native_valid=int((keep&n).sum()),NA_valid=int((keep&na).sum())))
        f=f.loc[keep].reset_index(drop=True)
        climate,month,n,na,users=climate[keep],month[keep],n[keep],na[keep],users[keep]
        phase=(month+6*(f.latitude.to_numpy()<0))*2*np.pi/12
        x=np.column_stack((climate.mean(1),climate[:,:,0].std(1),climate[:,:,2].std(1),
                           np.sin(phase),np.cos(phase),climate[np.arange(len(f)),month]))
        y=(f[list(F.COLS)].to_numpy(float)-F.CENTER)/F.SCALE
        p=D.payload(y,*np.quantile(y[n],[.2,.8],axis=0))
        high=p[:,:27].reshape(-1,3,3,3)[:,:,2,:].sum((1,2))
        grid=(np.floor((f.latitude.to_numpy()+90)/5)*100+np.floor((f.longitude.to_numpy()+180)/5)).astype(int)
        collect(sp,x,x[n],n,B.R.block(f),y,users,grid,na,high,p,fixed=CUTS[sp])
    pd.DataFrame(counts).to_csv(out/'worldclim_counts.csv',index=False)
    from analysis.v5.audit_regional_thermal_hv import verify_four
    class Directory:
        def open(self,name):
            return out/name
    verify_four(Directory())

if __name__=='__main__':
    run()
