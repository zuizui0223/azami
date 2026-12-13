"""Synthetic tests: exact support, climate-only balance and population identities."""
import numpy as np
import jtnm_observer_balance as B
rng=np.random.default_rng(324)
checks=0

def group(x,mass=1.,offset=0):
    y=rng.normal(size=(len(x),3))+offset;v=rng.uniform(0,1,(len(x),3))
    return (mass,y,v,np.asarray(x,float))

def validate(r,groups,mode):
    global checks
    assert r is not None and len(r)==4
    for a,t in enumerate(r):
        for name in ('raw','balanced'):
            B.D.close(t[name+'_population'],np.array(t[name+'_within'])+t[name+'_between']);checks+=3
        for name in ('within','between','population','climate','climate_square'):
            assert np.isfinite(t['balanced_'+name]).all()
        assert .5-B.TOL<=t['min_relative_ess']<=1+B.TOL
        for field,k in [('climate',5),('climate_square',5)]:
            if field=='climate_square' and mode=='mean':continue
            B.D.close(t['balanced_'+field],r[0]['balanced_'+field]);checks+=k
        raw=np.zeros(3);bw=np.zeros(3)
        for mass,mu,var,x in groups[a]:raw+=mass*var.mean(0);bw+=mass*mu.var(0)
        B.D.close(t['raw_within'],raw);B.D.close(t['raw_between'],bw);checks+=6

# Same climates, distinct phenotype means: balance must not fabricate differences.
for _ in range(20):
    x=rng.normal(size=(24,5));groups=[[group(x,.3,a),group(x,.7,a)] for a in range(4)]
    for mode in B.MODES:
        r=B.balance(groups,mode);validate(r,groups,mode)
        for t in r:
            B.D.close(t['l1'],0.);B.D.close(t['raw_population'],t['balanced_population']);checks+=4
# Known common continuous support despite unequal observer composition.
for _ in range(20):
    base=rng.normal(size=(10,5));groups=[]
    for a in range(4):
        repeat=np.ones(10,int)*2;repeat[a]+=1;repeat[(a+4)%10]-=1
        xx=np.repeat(base,repeat,axis=0);groups.append([group(xx,.2),group(xx,.8)])
    for mode in B.MODES:validate(B.balance(groups,mode),groups,mode)
# Strict bounds imply disjoint support cannot be rescued.
for mode in B.MODES:
    assert B.balance([[group(np.full((10,5),a))] for a in range(4)],mode) is None
# Outcome-independent weighting: rescaling outcomes changes variance but not climate/ESS.
x=rng.normal(size=(20,5));groups=[[group(x)] for a in range(4)]
r=B.balance(groups,'mean_square');z=B.balance([[(w,3*y+10,9*v,x) for w,y,v,x in g] for g in groups],'mean_square')
for a,b in zip(r,z):
    for field in ('l1','min_relative_ess','balanced_climate','balanced_climate_square'):B.D.close(a[field],b[field]);checks+=np.size(a[field])
    B.D.close(np.array(a['balanced_population'])*9,b['balanced_population']);checks+=3
# Real roster gates and common-parent mass calculation (2 contexts, one infeasible).
arms=[];parts=[];xs=[]
for a in range(2):
    n=2*2*2*12;c=np.repeat([0,1],n//2);f=np.tile(np.repeat([0,1],24),2);g=np.tile(np.repeat([0,1],12),4);month=np.ones(n,int)
    u=np.arange(n).astype(str);w=np.ones(n);y=rng.normal(size=(n,3));x=np.zeros((n,5));x[c==1]=a
    arms.append((c,w,y,u,f));parts.append({'geo5':(g,np.ones(n,bool)),'geo1':(g,np.ones(n,bool)),'month':(month,np.ones(n,bool))});xs.append(x)
for spec in B.SPECS:
    old={'common_mass':1.,'contexts':2,'panels':[]}
    for h in (0,1):
        panel={}
        for name,aa,pp,x in zip(('reference','target'),arms,parts,xs):
            c,w,y,u,f=aa;g=pp[spec.split('_')[0]][0]
            var=np.array([y[(c==cc)&(g==gg)&(f==h)].var(0) for cc in (0,1) for gg in (0,1)]).mean(0)
            sample=var*12/11
            for field,val in [('population',var),('expect',sample),('within_observer',np.zeros(3)),('between_observer',sample),('climate',x[f==h].mean(0))]:panel[name+'_'+field]=val.tolist()
        old['panels'].append(panel)
    r=B.aggregate(arms,parts,xs,np.array([.5,.5]),spec,old)
    for s in r.values():
        B.D.close(s['common_mass'],.5);assert s['contexts']==1 and s['prior_contexts']==2;checks+=1
        for p in s['panels']:B.D.close(p['delta_balanced_climate'],0.);checks+=5
print('PASS',checks,'scalar checks, bounded LP common support, exact moment balance, outcome independence and unsupported contexts')
