"""Within 1 km: compare two distance bands on identical partner dates."""
from pathlib import Path
import json
import sys
import numpy as np
import pandas as pd
from analysis.v5 import part2_r4_chroma_year as y

q=y.q
OUT=Path('work/submission/part2_r4_micro')


def contrasts(x,i,j,stamp,d,gps):
    # Direct contrast does not require a distant partner.
    short=d<q.C[0]
    local=d<q.C[1]
    far=~local
    mid=local&~short
    def calc(ok,first):
        return y.per_focal(x,i[ok],j[ok],first[ok],stamp[ok])
    rows=dict(full=calc(local|far,local),mid_far=calc(mid|far,mid),
              short_far=calc(short|far,short),direct=calc(local,short),
              no_zero=calc(local&(d>1.e-10),short),
              accuracy30=calc(local&gps[i]&gps[j],short))
    keys,inv=np.unique(np.stack([i,stamp],axis=1),axis=0,return_inverse=True)
    inv=inv.ravel()
    triple=np.logical_and.reduce([np.bincount(inv,w)>0 for w in [short,mid,far]])[inv]
    for tag,a,b in [('short_mid',short,mid),('short_regional',short,far),('mid_regional',mid,far)]:
        rows[tag]=calc(triple&(a|b),a)
    for col in [0,2]:
        np.testing.assert_allclose(rows['short_mid'][:,col],rows['short_regional'][:,col],equal_nan=True)
        np.testing.assert_allclose(rows['short_mid'][:,col+1],rows['mid_regional'][:,col],equal_nan=True)
    eligible=np.isfinite(rows['mid_far'][:,0])
    assert np.isfinite(rows['full'][eligible,0]).all()
    rows['full_restricted']=np.where(eligible[:,None],rows['full'],np.nan)
    rows['lost']=np.where(eligible[:,None],np.nan,rows['full'])
    # Keep exactly the same focal records and dates as mid_far, allowing
    # additional partners below 100 m on those dates only.
    shared=((np.bincount(inv,mid)>0)&(np.bincount(inv,far)>0))[inv]
    rows['full_dates']=calc(shared,local)
    np.testing.assert_allclose(rows['full_dates'][:,[1,3,4]],rows['mid_far'][:,[1,3,4]],equal_nan=True)
    return rows


def run():
    data=q.cohort()
    prior=pd.read_csv('analysis/v5/results/r4_chroma_year/year.csv').set_index(['species','status','window'])
    rows=[]
    for (sp,state),f in data.items():
        x=f.x.to_numpy()
        u=f.user_id.to_numpy()
        z=q.unit(f.latitude.values,f.longitude.values)
        date=pd.to_datetime(f.observed_on,format='mixed',utc=True)
        assert date.notna().all()
        block=q.r.grid(f.latitude.values,f.longitude.values,5)
        gps=(f.precision_m.gt(0)&f.precision_m.le(30)).values
        i,j,near,s,lag=y.edges(z,u,date)
        d=np.linalg.norm(z[i]-z[j],axis=1)
        assert np.array_equal(near,d<q.C[1])
        cases=dict(same=lag==0,other=lag>0)
        if state=='introduced':
            inner=q.climate(data[sp,'native'],f)
            cases.update(inner=(lag>0)&inner[i]&inner[j],outer=(lag>0)&~inner[i]&~inner[j])
        for name,w in cases.items():
            ans=contrasts(x,i[w],j[w],s[w],d[w],gps)
            for tag,v in ans.items():
                result=y.summary(v,np.ones(len(x),bool),u,block)
                if tag=='full' or (tag=='mid_far' and name=='other'):
                    old=prior.loc[sp,state,name if tag=='full' else 'separated']
                    for field in ['focals','dates','near_msd','far_msd','ratio']:
                        np.testing.assert_allclose(result[field],old[field],rtol=1.e-7)
                rows.append(dict(species=sp,status=state,window=name,contrast=tag,**result))
        print('Verified',sp,state,flush=True)
    q.r.save(dict(micro=rows),OUT)
    (OUT/'receipt.json').write_text(json.dumps(dict(records=161089,rows=len(rows),aggregate_only=True)))
    validate()


def validate():
    assert {p.name for p in OUT.iterdir()}=={'micro.csv','receipt.json'}
    d=pd.read_csv(OUT/'micro.csv')
    assert len(d)==144 and not d.duplicated(['species','status','window','contrast']).any()
    assert set(d.select_dtypes(exclude='number'))=={'species','status','window','contrast'}
    assert set(d.species)=={q.A,q.V} and set(d.status)=={'native','introduced'}
    assert not set(d)&{'latitude','longitude','obs_id','user_id','day','year','cell'}
    r=d[d.reported==1]
    np.testing.assert_allclose(r.ratio,r.near_msd/r.far_msd)
    assert (r.focals>=20).all() and (r.users>=10).all() and (r.blocks>=2).all()
    print('PASS aggregate release')


def test():
    x=np.array([0.,1.,2.,3.,4.,5.,6.])
    z=q.unit(np.zeros(7),np.array([0,.0003,.004,.15,.0002,.15,.004]))
    i=np.zeros(6,int)
    a=contrasts(x,i,np.arange(1,7),np.array([1,1,1,2,2,3]),np.linalg.norm(z[1:]-z[0],axis=1),np.ones(7,bool))
    np.testing.assert_allclose(a['direct'][0],[1,4,1,2,1])
    np.testing.assert_allclose(a['full_dates'][0],[2.5,9,1.5,3,1])
    np.testing.assert_allclose(a['full'][0],[9.25,17,2.75,4,2])
    np.testing.assert_allclose(a['mid_far'][0],[4,9,2,3,1])
    assert np.isnan(a['lost']).all()
    print('PASS focal, date and band matching')


if __name__=='__main__':
    if '--self-test' in sys.argv:
        test()
    elif '--validate' in sys.argv:
        validate()
    else:
        run()
