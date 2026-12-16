"""Do nearby records retain chroma similarity across observation years?"""
import sys
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from analysis.v5 import part2_r4_chroma_near as q

OUT=Path('work/submission/part2_r4_year')
VARS=['same','other','one','two_plus','three_plus','precision','separated','inner','outer','north_america','southern_africa']


def edges(z,u,date):
    # Search the regional pool only for focal records having a nearby candidate.
    tree=cKDTree(z)
    p=tree.query_pairs(q.C[1],output_type='ndarray')
    i,j=np.r_[p[:,0],p[:,1]],np.r_[p[:,1],p[:,0]]
    year=date.dt.year.to_numpy()
    doy=date.dt.dayofyear.to_numpy()
    seasonal=doy+((~date.dt.is_leap_year)&(date.dt.month>2)).to_numpy(int)
    close=np.where(year[i]==year[j],abs(doy[i]-doy[j]),abs(seasonal[i]-seasonal[j]))<=7
    close &= (u[i]!=u[j])&(np.linalg.norm(z[i]-z[j],axis=1)<q.C[1])
    i,j=i[close],j[close]
    stamp=year*400+doy
    a,b=[],[]
    for k in np.unique(i):
        candidates=np.asarray(tree.query_ball_point(z[k],q.C[3]),int)
        match=np.isin(stamp[candidates],stamp[j[i==k]])&(u[candidates]!=u[k])
        pool=candidates[match]
        d=np.linalg.norm(z[pool]-z[k],axis=1)
        pool=pool[(d>=q.C[2])&(d<q.C[3])]
        a.extend([k]*len(pool))
        b.extend(pool.tolist())
    ii,jj=np.r_[i,np.asarray(a,int)],np.r_[j,np.asarray(b,int)]
    near=np.arange(len(ii))<len(i)
    return ii,jj,near,stamp[jj],abs(year[ii]-year[jj])


def per_focal(x,i,j,near,stamp):
    # Average partners within each date and give shared partner dates equal weight.
    result=np.full((len(x),5),np.nan)
    if not len(i):
        return result
    keys,ind=np.unique(np.column_stack([i,stamp]),axis=0,return_inverse=True)
    ind=ind.ravel()
    support=np.bincount(ind,near)>0
    support &= np.bincount(ind,~near)>0
    focal=keys[support,0]
    n=np.bincount(focal,minlength=len(x))
    good=n>0
    result[good,4]=n[good]
    for t,sel in enumerate((near,~near)):
        y=abs(x[i[sel]]-x[j[sel]])
        for h,z in enumerate([y*y,y]):
            means=q.means(ind[sel],z,len(keys))[support]
            result[good,t+2*h]=q.means(focal,means,len(x))[good]
    return result


def summary(values,select,u,block):
    ok=select&np.isfinite(values[:,0])
    n=int(ok.sum())
    b,ix=np.unique(block[ok],return_inverse=True)
    nu=len(np.unique(u[ok]))
    out=dict(focals=n,users=nu,blocks=len(b),reported=0)
    if n<20 or nu<10 or len(b)<2:
        return out
    a,c,d,e,f=values[ok].T
    leave=(a.sum()-np.bincount(ix,a))/(c.sum()-np.bincount(ix,c))
    weights=q.balance(u[ok])
    return dict(out,reported=1,dates=int(sum(f)),near_msd=a.mean(),far_msd=c.mean(),ratio=a.mean()/c.mean(),
                near_mad=d.mean(),far_mad=e.mean(),absolute_ratio=d.mean()/e.mean(),
                observer_ratio=(weights@a)/(weights@c),omit_min=leave.min(),omit_max=leave.max(),
                below=int((leave<1).sum()))


def run():
    source=q.cohort()
    rows=[]
    previous=pd.read_csv('analysis/v5/results/r4_chroma_near/paired.csv')
    for (species,status),frame in source.items():
        x=frame.x.to_numpy()
        u=frame.user_id.to_numpy()
        z=q.unit(frame.latitude.values,frame.longitude.values)
        date=pd.to_datetime(frame.observed_on,format='mixed',utc=True)
        assert date.notna().all()
        block=q.r.grid(frame.latitude.values,frame.longitude.values,5)
        gps=(frame.precision_m.gt(0)&frame.precision_m.le(100)).values
        i,j,near,stamp,lag=edges(z,u,date)
        masks=dict(same=lag==0,other=lag>0,one=lag==1,two_plus=lag>=2,three_plus=lag>=3,
                   precision=(lag>0)&gps[i]&gps[j],
                   separated=(lag>0)&(np.linalg.norm(z[i]-z[j],axis=1)>=q.C[0]))
        if status=='introduced':
            inner=q.climate(source[species,'native'],frame)
            masks.update(inner=(lag>0)&inner[i]&inner[j],outer=(lag>0)&~inner[i]&~inner[j])
            if species==q.V:
                regions=q.r.regions(frame)
                for num,name in [(1,'north_america'),(3,'southern_africa')]:
                    masks[name]=(lag>0)&(regions[i]==num)&(regions[j]==num)
        vals={k:per_focal(x,i[w],j[w],near[w],stamp[w]) for k,w in masks.items()}
        allrows=np.ones(len(x),bool)
        for a,b in [('same','other'),('one','two_plus')]:
            common=np.isfinite(vals[a][:,0])&np.isfinite(vals[b][:,0])
            for k in (a,b):
                vals[k+'_shared']=np.where(common[:,None],vals[k],np.nan)
        for k,v in vals.items():
            out=summary(v,allrows,u,block)
            if k=='same':
                old=previous[(previous.species==species)&(previous.status==status)&(previous.variant=='partner_date')].iloc[0]
                for col in ['focals','near_msd','far_msd','near_mad','far_mad']:
                    np.testing.assert_allclose(out[col],old[col],rtol=1.e-7)
            rows.append(dict(species=species,status=status,window=k,**out))
        print('Verified',species,status,flush=True)
    q.r.save(dict(year=rows),OUT)
    (OUT/'receipt.json').write_text(json.dumps(dict(records=161089,rows=len(rows),aggregate_only=True),indent=2))
    validate()


def validate():
    assert {p.name for p in OUT.iterdir()}=={'year.csv','receipt.json'}
    d=pd.read_csv(OUT/'year.csv')
    assert len(d)==50 and not d.duplicated(['species','status','window']).any()
    assert set(d.select_dtypes(exclude='number'))=={'species','status','window'}
    assert set(d.window)<=(set(VARS)|{s+'_shared' for s in VARS})
    assert set(d.species)=={q.A,q.V} and set(d.status)=={'native','introduced'}
    assert not set(d)&{'latitude','longitude','obs_id','user_id','day','year','cell'}
    f=d[d.reported==1]
    np.testing.assert_allclose(f.ratio,f.near_msd/f.far_msd)
    np.testing.assert_allclose(f.absolute_ratio,f.near_mad/f.far_mad)
    assert (f.focals>=20).all() and (f.users>=10).all() and (f.blocks>=2).all()
    print('PASS release audit')


def test():
    day=pd.Series(pd.to_datetime(['2024-06-01','2023-06-08','2023-06-08','2022-06-01','2022-06-02','2023-06-09','2023-06-08']))
    z=q.unit(np.zeros(7),np.array([0,.004,.2,.005,.3,.006,.001]))
    i,j,b,s,l=edges(z,np.array([0,1,2,3,4,5,0]),day)
    w=l>0
    v=per_focal(np.array([5.,7.,11.,20.,21.,55.,60.]),i[w],j[w],b[w],s[w])
    np.testing.assert_allclose(v[0],[4,36,2,6,1])
    print('PASS leap years, dates, excluded users and distance bands')


if __name__=='__main__':
    if '--self-test' in sys.argv:
        test()
    elif '--validate' in sys.argv:
        validate()
    else:
        run()
