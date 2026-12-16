"""Date-paired near/far observations without reusing a record in a draw.

Reported quantiles describe sensitivity to the matching order only. They
are neither confidence intervals nor independent biological replicates.
"""
import json
from pathlib import Path
import random
import sys
import numpy as np
import pandas as pd
from analysis.v5 import part2_r4_chroma_near as q
from analysis.v5 import part2_r4_chroma_influence as r

OUT=Path('work/submission/part2_r4_triplets')
SEED=20261216
DRAWS=199
SCENARIOS=('records','observers','exclude_100m','other_date','same_day','precision','inner','outer')


def choices(left,right,band,day,users):
    """For each focal, index complete pairs by the partners' shared date."""
    arms={}
    for i,j,b in zip(left.tolist(),right.tolist(),band.tolist()):
        v=arms.setdefault((i,int(day[j])),([],[]))
        v[int(b==3)].append(j)
    stock={}
    for (i,_),(near,far) in arms.items():
        if not near or not far:
            continue
        if len({users[j] for j in near+far})<2:
            continue
        stock.setdefault(i,[]).append((near,far))
    return stock


def draw(stock,users,only_people,rng):
    # Select without looking at chroma. Never use the same record twice.
    used=set()
    def pick(i):
        ui=users[i]
        for near,far in rng.sample(stock[i],len(stock[i])):
            a=[j for j in near if (users[j] if only_people else j) not in used]
            b=[k for k in far if (users[k] if only_people else k) not in used]
            if not a or not b:
                continue
            rng.shuffle(a)
            for j in a:
                possible=[k for k in b if users[k]!=users[j]]
                if possible:
                    k=rng.choice(possible)
                    used.update((ui,users[j],users[k]) if only_people else (i,j,k))
                    return (i,j,k)
    anchors=list(stock)
    rng.shuffle(anchors)
    keep=[]
    for i in anchors:
        if (users[i] if only_people else i) in used:
            continue
        selected=pick(i)
        if selected is not None:
            keep.append(selected)
    out=np.array(keep,dtype=np.int64).reshape((-1,3))
    assert len(used)==out.size
    return out


def match(stock,x,users,year,day,z,block,scenario,seed,n_draws=DRAWS):
    rng=random.Random(seed)
    people=users.tolist()
    samples=[]
    for _ in range(n_draws):
        ids=draw(stock,people,scenario=='observers',rng)
        if not ids.size:
            continue
        i,j,k=ids.T
        assert np.unique(ids).size==ids.size
        if scenario=='observers':
            assert np.unique(users[ids]).size==ids.size
        assert np.all((users[i]!=users[j])&(users[i]!=users[k])&(users[j]!=users[k]))
        assert np.all((year[i]==year[j])&(year[j]==year[k])&(day[j]==day[k])&(np.abs(day[i]-day[j])<=7))
        close=np.linalg.norm(z[i]-z[j],axis=1)
        away=np.linalg.norm(z[i]-z[k],axis=1)
        assert (close<q.C[1]).all() and ((away>=q.C[2])&(away<q.C[3])).all()
        if scenario=='exclude_100m':
            assert (close>=q.C[0]).all()
        if scenario=='other_date':
            assert (day[i]!=day[j]).all()
        if scenario=='same_day':
            assert (day[i]==day[j]).all()
        a=np.abs(x[i]-x[j])
        b=np.abs(x[i]-x[k])
        samples.append((len(i),len(np.unique(users[ids])),len(np.unique(block[i])),
                        np.mean(a*a),np.mean(b*b),np.mean(a),np.mean(b)))
    row=dict(scenario=scenario,candidate_focals=len(stock),draws=len(samples),reported=0)
    if not samples:
        return row
    n,nu,nb,near,far,absnear,absfar=np.array(samples).T
    row.update(n_min=int(n.min()),n_median=int(np.median(n)),n_max=int(n.max()),
               min_users=int(nu.min()),min_focal_blocks=int(nb.min()))
    if len(samples)!=n_draws or n.min()<20 or nb.min()<2 or nu.min()<10:
        return row
    row['reported']=1
    for tag,a,b in [('msd',near,far),('mad',absnear,absfar)]:
        ratios=a/b
        row.update({tag+'_near_mean':a.mean(),tag+'_far_mean':b.mean(),tag+'_ratio_means':a.mean()/b.mean(),
                    tag+'_p025':np.quantile(ratios,.025),tag+'_median':np.median(ratios),
                    tag+'_p975':np.quantile(ratios,.975),tag+'_below':int((ratios<1).sum())})
    return row


def run():
    data=q.cohort()
    tables=dict(triplets=[],reference=[])
    for batch,(key,expected) in enumerate(q.CENSUS.items()):
        f=data[key]
        species,status=key
        assert len(f)==expected[0]
        meta=dict(species=species,status=status)
        dates=pd.to_datetime(f.observed_on,format='mixed',utc=True)
        assert dates.notna().all()
        year=dates.dt.year.to_numpy(int)
        day=dates.dt.dayofyear.to_numpy(int)
        user=np.unique(f.user_id.values,return_inverse=True)[1]
        accurate=(f.precision_m.gt(0)&f.precision_m.le(100)).values
        z=q.unit(f.latitude.values,f.longitude.values)
        cell,block=[r.grid(f.latitude.values,f.longitude.values,d) for d in (1,5)]
        x=f.x.to_numpy()
        i,j,b=q.enumerate_edges(z,year,day,user)
        w=(b!=2)&(np.abs(day[i]-day[j])<=7)
        i,j,b=i[w],j[w],b[w]
        inner=q.climate(data[species,'native'],f) if status=='introduced' else np.ones(len(f),bool)
        for variant in ('week','partner_date'):
            info,v=q.estimates(x,user,cell,block,day,i,j,b,variant,accurate,inner)
            assert info['reported']==1
            tables['reference'].append(dict(**meta,**v[0]))
        for no,sc in enumerate(SCENARIOS):
            if sc in ('inner','outer') and status!='introduced':
                continue
            ok=np.ones(len(i),bool)
            if sc=='precision':
                ok=accurate[i]&accurate[j]
            if sc=='exclude_100m':
                ok=b>=1
            if sc=='other_date':
                ok=day[i]!=day[j]
            if sc=='same_day':
                ok=day[i]==day[j]
            if sc in ('inner','outer'):
                use=inner if sc=='inner' else ~inner
                ok=use[i]&use[j]
            options=choices(i[ok],j[ok],b[ok],day,user)
            summary=match(options,x,user,year,day,z,block,sc,SEED+100*batch+no)
            tables['triplets'].append(dict(**meta,**summary))
        print('Verified all draws',species,status,flush=True)
    OUT.mkdir(exist_ok=False,parents=True)
    r.save(tables,OUT)
    receipt=dict(aggregate_only=True,source=161089,seed=SEED,draws=DRAWS,
                 rows={k:len(v) for k,v in tables.items()})
    (OUT/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    validate()


def validate():
    assert {p.name for p in OUT.iterdir()}=={'triplets.csv','reference.csv','receipt.json'}
    d,a=[pd.read_csv(OUT/(k+'.csv')) for k in ('triplets','reference')]
    allowed=dict(species={q.A,q.V},status={'native','introduced'},scenario=set(SCENARIOS),
                 variant={'week','partner_date'},weighting={'focal'})
    for df in (d,a):
        assert not set(df)&{'obs_id','user_id','latitude','longitude','day','block','cell'}
        for c in df.select_dtypes(exclude='number'):
            assert c in allowed and set(df[c])<=allowed[c]
    assert len(d)==28 and len(a)==8
    assert not d.duplicated(['species','status','scenario']).any()
    assert d.loc[d.scenario=='records','reported'].sum()==4
    ok=d[d.reported==1]
    assert ok.draws.eq(DRAWS).all() and (ok.n_min>=20).all()
    for field in ('msd','mad'):
        np.testing.assert_allclose(ok[field+'_ratio_means'],ok[field+'_near_mean']/ok[field+'_far_mean'])
        assert (ok[field+'_p025']<=ok[field+'_median']).all() and (ok[field+'_median']<=ok[field+'_p975']).all()
    print('PASS coverage, ratio, quantile and release checks')


def self_test():
    # Reuse of an observer across clusters is permitted only in record mode.
    groups=np.arange(40)
    z=q.unit(np.repeat(groups,3),np.tile([0,.004,.4],40))
    day=np.tile([100,101,101],40)
    users=np.arange(120)
    users[3::6]=users[::6]
    year=np.full(120,2023)
    x=np.tile([15.,16.,20.],40)
    i,j,b=q.enumerate_edges(z,year,day,users)
    stock=choices(i,j,b,day,users)
    for scenario,size in [('records',40),('observers',20)]:
        stats=match(stock,x,users,year,day,z,np.repeat(groups,3),scenario,123,10)
        assert stats['n_min']==size==stats['n_max'] and stats['reported']==1
        np.testing.assert_allclose([stats['msd_median'],stats['mad_median']],[1/25,.2])
    assert not choices(np.array([0,0]),np.array([1,2]),np.array([0,3]),day,np.array([1,2,2]))
    print('PASS disjoint records, disjoint observers, date and direction checks')


if __name__=='__main__':
    if '--self-test' in sys.argv:
        self_test()
    elif '--validate' in sys.argv:
        validate()
    else:
        run()
