"""Source-free exhaustive expectation and same-support regression tests."""
import itertools
import numpy as np
import jtnm_equal_depth as D
import jtnm_variance_factors as F

rng=np.random.default_rng(31801)
checks=0
# Exhaust all 5-out-of-6 draws, and all choices of one of two records.
for j in range(30):
    y=rng.normal(size=(12,3));x=rng.normal(size=(12,5));u=np.repeat(np.arange(6).astype(str),2);w=rng.uniform(.01,2,12)
    a=D.group(y,x,w,u,j)
    z=np.array([y[np.array(inds)*2+np.array(recs)].var(0,ddof=1) for inds in itertools.combinations(range(6),5) for recs in itertools.product(range(2),repeat=5)])
    np.testing.assert_allclose(z.mean(0),a['expect'],atol=1e-12,rtol=0);checks+=3
    np.testing.assert_allclose(y.var(0),a['population'],atol=1e-12,rtol=0);checks+=3
    np.testing.assert_allclose(x.mean(0),a['climate'],atol=1e-12,rtol=0);checks+=5
    assert a['draw'].shape==(D.DRAWS,3)
# Fixture: two climates, two months, two local groups, both observer halves.
# unequal records per observer, no overlap of observer names across arms.
for j in range(16):
    arms=[];parts=[];climate=[]
    for r in range(2):
        rows=[]
        for c,g,t,h,o in itertools.product(range(2),range(2),range(2),range(2),range(8)):
            for n in range(1+(o%3)):
                y=rng.normal(size=3)*(1+r*.4)+g+t*.3
                x=rng.normal(size=5)+c+t*.5+r*.1
                rows.append((c,g,t,h,f'{r}-{c}-{g}-{t}-{h}-{o}',y,x,rng.uniform(.1,2)))
        c,g,t,h,u,y,x,w=zip(*rows);c,g,t,h,u,y,x,w=map(np.array,(c,g,t,h,u,y,x,w))
        # Force some unsupported month contexts, using zero weight or unknown month.
        if j%4==1 and r==1:w[(c==0)&(t==1)&(h==1)]=0
        if j%4==2 and r==1:t=t.copy();t[c==1]=-1
        if j%4==3 and r==1:w[c==1]=0
        arms.append((c,w,y,u,h));parts.append({'geo5':(g,np.ones(len(g),bool)),'geo1':(g,np.ones(len(g),bool)),'month':(t,t>=0)});climate.append(x)
    m=D.M.common([F.profile(F.slice_arm(a,a[4]==h),2) for h in (0,1) for a in arms]);assert m.sum()>0
    for s in D.SPECS:
        a=D.aggregate(arms,parts,climate,m,s,j);b=D.aggregate(arms,parts,climate,m,s,j)
        assert a==b
        if a['status']!='descriptive':continue
        assert 0<a['common_mass']<=m.sum()+D.TOL
        if s in ('geo5','geo1'):
            old=F.repeated(arms,parts,m,s)
            D.close(a['common_mass'],old['common_mass']);checks+=1
            for tag in ('reference','target'):
                D.close(np.mean([p[tag+'_plugin'] for p in a['panels']],0),old[tag+'_within']);checks+=3
        for p in a['panels']:
            for tag in ('reference','target'):
                D.close(p[tag+'_expect'],np.array(p[tag+'_within_observer'])+p[tag+'_between_observer']);checks+=3
                D.close(p[tag+'_local_pooled_population'],np.array(p[tag+'_population'])+p[tag+'_between_month']);checks+=3
                assert p[tag+'_min_observers']>=5
            for name in ('expect','plugin','mean','climate','draw','population','local_pooled_population'):
                D.close(p['delta_'+name],np.array(p['target_'+name])-p['reference_'+name]);checks+=np.size(p['delta_'+name])
# Unsupported case: no matched month despite common climate.
c=np.zeros(40,int);f=np.repeat([0,1],20);g=c.copy();u=np.arange(40).astype(str);y=rng.normal(size=(40,3));w=np.ones(40);x=np.zeros((40,5));a=(c,w,y,u,f)
parts=[{'geo5':(g,np.ones(40,bool)),'month':(np.full(40,i),np.ones(40,bool))} for i in range(2)]
assert D.aggregate([a,a],parts,[x,x],np.ones(1),'geo5_month','disjoint')['status']=='no_repeat_support'
print('PASS',checks,'scalar checks, exhaustive finite-roster sampling expectation, original geo support and plugin replay, deterministic draws, missing and unsupported contexts')
