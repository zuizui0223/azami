"""Cross-trait ranking on verified Part II aggregates; no raw data or inference."""
import argparse, hashlib, json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd

HASHES = {
    'continuous': 'b4a2167948ad3d20b586f33cbc08219b24471f671d32e0c5cffa0825a7dc3a6e',
    'bio15': '4ebadd672bce37951996c29155e0ca98f64dbc9baa27a9aca7f4dfd6575232b9',
    'multiaxis': 'd0ab6fc740760cad55b0b826bd965eeb6d6b78e0fd06842572e61e6de199db2a',
}
TRAITS = ['chroma', 'angle', 'outline']
LEVELS = ['low', 'middle', 'high']
BASE = ['species','comparison','scale','region','continent','background','weight']
TOL = 1e-9

def close(a,b):
    np.testing.assert_allclose(a,b,atol=TOL,rtol=0)

def tv(a,b):
    return float(.5*np.abs(a-b).sum())

def tv_bounds(a,k,m):
    # Actual and known transported subprobabilities; missing mass can take any simplex allocation.
    a=np.asarray(a,float); k=np.asarray(k,float); u=max(0.,m-k.sum())
    close(a.sum(),m); assert min(a.min(),k.min())>=-TOL and k.sum()<=m+TOL
    lo=float(np.maximum(k-a,0).sum()/m)
    hi=max(tv(a,k+u*v)/m for v in np.eye(len(a)))
    assert 0<=lo<=hi+TOL and hi<=1+TOL
    return lo,hi,u/m

def read(path,name,files):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==HASHES[name]
    with ZipFile(path) as z:
        assert z.testzip() is None
        r=json.loads(z.read('receipt.json'));assert r['source']==161089 and r['status']=='COMPLETE'
        return [pd.read_csv(z.open(f+'.csv')) for f in files]

def rank(d,keys):
    assert not d.duplicated(keys+['trait']).any()
    rows=[]
    for key,g in d.groupby(keys,sort=True):
        g=g.set_index('trait').loc[TRAITS]; lo=g.lower_TV.to_numpy(); hi=g.upper_TV.to_numpy()
        gaps=[lo[i]-max(hi[j] for j in range(3) if j!=i) for i in range(3)]
        winners=[t for t,gap in zip(TRAITS,gaps) if gap>TOL];assert len(winners)<=1
        rows.append(dict(zip(keys,key),winner=winners[0] if winners else 'unresolved',
            max_dominance_gap=max(gaps),**{f'{t}_{b}':float(g.loc[t,b+'_TV']) for t in TRAITS for b in ['lower','upper']}))
    return pd.DataFrame(rows)

def native_compare(d,keys):
    k=[x for x in keys if x!='comparison']+['trait']
    a=d[d.comparison=='introduced_vs_native'].merge(d[d.comparison=='native_split_observer'],on=k,suffixes=('_intro','_native'),validate='one_to_one')
    a['comparison_result']=np.select([a.lower_TV_intro>a.upper_TV_native+TOL,a.upper_TV_intro<a.lower_TV_native-TOL],['larger','smaller'],default='unresolved')
    return a[k+['lower_TV_intro','upper_TV_intro','lower_TV_native','upper_TV_native','comparison_result']]

def run(continuous,bio15,multiaxis,out):
    rng=np.random.default_rng(7)
    for _ in range(200):
        a=rng.dirichlet(np.ones(3));k=rng.dirichlet(np.ones(3))*.8
        lo,hi,_=tv_bounds(a,k,1.)
        for _ in range(10):
            v=tv(a,k+.2*rng.dirichlet(np.ones(3)));assert lo-TOL<=v<=hi+TOL
    c,cur=read(continuous,'continuous',['summary','scalar_curves'])
    b,t,s=read(bio15,'bio15',['strata','transport','slopes'])
    m,jv,support,replay=read(multiaxis,'multiaxis',['transport','joint_tv','support','marginal_replay'])
    assert (len(c),len(cur),len(b),len(t),len(s),len(m),len(jv),len(support),len(replay))==(40,1189,1296,3456,144,138240,960,480,288)
    ck=['species','weight','background','adjustment','projection'];close(c.common_mass+c.trait_TV,1.)
    assert not c.duplicated(ck).any() and not cur.duplicated(ck+['trait_native_SD']).any()
    cur=cur.assign(n=cur.native_density*.25,i=cur.introduced_density*.25)
    cur['overlap']=np.minimum(cur.n,cur.i);cur['tv']=.5*abs(cur.n-cur.i)
    u=cur.groupby(ck,as_index=False)[['n','i','overlap','tv']].sum().merge(c,on=ck,validate='one_to_one');assert len(u)==30
    close(u.n,u.curve_display_native_mass);close(u.i,u.curve_display_introduced_mass)
    close(u.overlap,u.curve_display_common_mass*u.common_mass)
    assert np.all(u.trait_TV>=u.tv-TOL) and np.all(u.trait_TV<=u.tv+(2-u.n-u.i)/2+TOL)
    ct=c[c.projection!='joint'].rename(columns={'projection':'trait'}).copy();ct['lower_TV']=ct.trait_TV;ct['upper_TV']=ct.trait_TV
    cr=rank(ct,ck[:-1]);assert len(cr)==10
    k=BASE+['adjustment','scenario'];br=[];events=[]
    assert not b.duplicated(k+['trait','level','climate']).any()
    for key,g in b.groupby(k+['trait'],sort=True):
        N,I=[g.pivot(index='level',columns='climate',values=a+'_joint_mass').loc[LEVELS,LEVELS].to_numpy() for a in ['reference','target']]
        close([N.sum(),I.sum()],[1.,1.]);p,q=N.sum(1),I.sum(1);a,d=N.sum(0),I.sum(0);h,l=N/a,I/d;w=np.minimum(a,d);w/=w.sum();pred=h@d
        conditional=sum(w[z]*tv(h[:,z],l[:,z]) for z in range(3));std=tv(h@w,l@w);assert std<=conditional+TOL
        br.append(dict(zip(k+['trait'],key),observed_TV=tv(p,q),conditional_TV=conditional,standardized_TV=std,coarse_transport_TV=tv(q,pred)))
        for z,v in enumerate(LEVELS):events.append(dict(zip(k+['trait'],key),level=v,reference=p[z],target=q[z]))
    br=pd.DataFrame(br);ev=pd.DataFrame(events);assert len(br)==144
    z=ev[ev.scenario=='full'].merge(replay,on=BASE+['adjustment','trait','level'],validate='one_to_one');assert len(z)==288
    for a in ['reference','target']:close(z[a],z[a+'_frequency'])
    means=s.assign(observed_mean_delta=s.target_mean-s.reference_mean,common_BIO15_mean_delta=s.common_target_mean-s.common_reference_mean)
    close(means.common_mass.to_numpy().reshape(-1,3).std(axis=1),0.)
    def components(df,keys,source):
        rows=[];assert not df.duplicated(keys+['trait','level']).any()
        for key,g in df.groupby(keys,sort=True):
            g=g.set_index(['trait','level']);meta=dict(zip(keys,key));mass={'full':1.,'shared':g.alpha.iloc[0],'excess':1-g.alpha.iloc[0]}[meta['functional']]
            assert mass>0
            for trait in TRAITS:
                x=g.loc[trait].loc[LEVELS];a=x.actual.to_numpy();p=x.predicted_lower.to_numpy();lo,hi,missing=tv_bounds(a,p,mass)
                close(x.predicted_upper-x.predicted_lower,missing*mass);close(x.residual_lower,x.actual-x.predicted_upper);close(x.residual_upper,x.actual-x.predicted_lower)
                rows.append(dict(**meta,trait=trait,component_mass=mass,represented_fraction=1-missing,lower_TV=lo,upper_TV=hi))
        return pd.DataFrame(rows)
    bk=k+['floor','functional'];bc=components(t[t.functional.isin(['full','shared','excess'])],bk,'bio15');assert len(bc)==864
    q=bc.query('functional=="full"').merge(br,on=k+['trait'],validate='many_to_one');assert len(q)==288
    # PR259 replay joint vs marginal events for all signed functionals, including covariance.
    mk=BASE+['resolution','measure','representation','floor','functional'];assert not m.duplicated(mk+['endpoint']).any()
    mm=m.assign(trait=m.endpoint.str.split(':').str[0],level=m.endpoint.str.split(':').str[1]);joint=mm[mm.trait=='joint'].copy()
    cols=['actual','predicted_lower','predicted_upper','reference_frequency']
    # Only actual, reference and lower masses on nonnegative coefficients add over joint events.
    for i,trait in enumerate(TRAITS):
        v=joint[joint.functional!='covariance'].assign(level=lambda x:x.endpoint.str.split(':').str[i+1]).groupby(mk+['level'],as_index=False)[['actual','predicted_lower','reference_frequency']].sum()
        w=v.merge(mm[(mm.trait==trait)&(mm.functional!='covariance')],on=mk+['level'],suffixes=('_joint',''),validate='one_to_one');assert len(w)==8640
        for col in ['actual','predicted_lower','reference_frequency']:close(w[col],w[col+'_joint'])
    mc=components(mm[(mm.trait!='joint')&mm.functional.isin(['full','shared','excess'])],mk,'multiaxis');assert len(mc)==8640
    # Data-processing lower bound for fully enumerated full joint-TV bounds.
    w=mc[mc.functional=='full'].merge(jv,on=mk[:-1],suffixes=('','_joint'),validate='many_to_one');assert len(w)==2880
    assert np.all(w.lower_TV<=w.lower_TV_joint+TOL) and np.all(w.upper_TV<=w.upper_TV_joint+TOL)
    mr=rank(mc,mk);rr=rank(bc,bk);assert (len(mr),len(rr))==(2880,288)
    nc=native_compare(mc,mk);nb=native_compare(bc[bc.scenario=='full'],bk);assert len(nc)==4320
    out.mkdir(parents=True,exist_ok=True)
    tables={'continuous':c,'continuous_rank':cr,'means_slopes':means,'coarse_bio15':br,'bio15_bounds':bc,'bio15_rank':rr,'bio15_native_context':nb,'multiaxis_bounds':mc,'multiaxis_rank':mr,'multiaxis_native_context':nc}
    for n,x in tables.items():x.to_csv(out/(n+'.csv'),index=False)
    receipt=dict(status='COMPLETE',source=161089,hashes=HASHES,rows={n:len(x) for n,x in tables.items()},synthetic_completions=2000,aggregate_only=True,no_causal_inference=True)
    (out/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt,indent=2))
    sel='comparison=="introduced_vs_native" and adjustment=="common_availability" and scenario=="full"'
    print('BIO15 continuous means');print(means.query(sel).groupby(['species','trait'])[['common_BIO15_mean_delta','observed_mean_delta']].agg(['min','max']).round(6).to_string())
    print('BIO15 continuous transport');print(bc.query(sel+' and floor=="represented" and functional=="full"').groupby(['species','trait'])[['lower_TV','upper_TV']].agg(['min','max']).round(6).to_string())
    sel='comparison=="introduced_vs_native" and floor=="represented"'
    print('All fixed represented rankings');print(mr.query(sel).groupby(['species','representation','resolution','functional','winner']).size().to_string())
    sel2='measure=="D1_PC3" and floor=="represented" and representation=="BIO15_RSDS" and resolution=="quintile" and functional=="full"'
    print('Two-axis primary and split');print(mc.query(sel2).groupby(['species','comparison','trait'])[['lower_TV','upper_TV']].agg(['min','max']).round(6).to_string());print('Native context',nc.query(sel2).groupby(['species','trait','comparison_result']).size())

if __name__=='__main__':
    p=argparse.ArgumentParser()
    for n in ('continuous','bio15','multiaxis','out'):p.add_argument('--'+n,type=Path,required=True)
    a=p.parse_args();run(a.continuous,a.bio15,a.multiaxis,a.out)
