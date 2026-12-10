"""Part II: joint three-category frequency changes on shared/excess climate mass.
Retrospective PR243 aggregate analysis; no raw data, new fit or causal inference.
"""
import argparse, hashlib, json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy.optimize import linprog

SHA='a1abe903f072fad54748e1b3ff971c64a83d937b6745fbe13f2887b872699ec3'
KEY=['species','comparison','scale','region','continent','weight','replicate','domain','floor']
COMP=('full','shared_mass','excess_mass')
TRAITS=('chroma','angle','outline')
TOL=1e-9

def close(a,b):
    np.testing.assert_allclose(a,b,rtol=0,atol=TOL)

def vector(low,high,mass):
    v=np.column_stack([low,mass-low-high,high]);assert v.min()>=-TOL
    return np.maximum(v,0.)

def tv(a,b):return .5*np.abs(a-b).sum(axis=-1)

def interval(a,L,m):
    # Equal total mass, arbitrary categorical allocation of missing mass m.
    close(a.sum(axis=-1),L.sum(axis=-1)+m)
    lo=np.maximum(L-a,0.).sum(axis=-1)
    hi=np.max(np.stack([tv(a,L+m[:,None]*e) for e in np.eye(3)]),axis=0)
    assert np.all(lo<=hi+TOL)
    return lo,hi

def test():
    rng=np.random.default_rng(913)
    for _ in range(30):
        a=rng.dirichlet(np.ones(3));L=rng.dirichlet(np.ones(3))*.6;m=.4
        lo,hi=interval(a[None,:],L[None,:],np.array([m]))
        # LP in q (unknown allocated mass) and absolute deviations u.
        A=np.block([[np.eye(3),-np.eye(3)],[-np.eye(3),-np.eye(3)]])
        r=linprog(np.r_[np.zeros(3),np.ones(3)/2],A_ub=A,b_ub=np.r_[a-L,L-a],A_eq=[np.r_[np.ones(3),np.zeros(3)]],b_eq=[m],bounds=(0,None),method='highs')
        assert r.success;close(lo,r.fun);assert hi[0]>=tv(a,L+m*rng.dirichlet(np.ones(3)))-TOL
    a=np.array([[.1,.3,.1],[.1,.3,.1]]);b=np.array([[.2,.2,.1],[0.,.4,.1]])
    close(tv(a,b).sum()-tv(a.sum(0),b.sum(0)),.2)
    lo,hi=interval(a[:1],a[:1],np.zeros(1));close([lo[0],hi[0]],[0,0])
    lo,hi=interval(np.zeros((1,3)),np.zeros((1,3)),np.zeros(1));close([lo[0],hi[0]],[0,0])
    print('PASS 30 simplex LP checks, cancellation and zero-mass cases')

def run(src,out):
    assert hashlib.sha256(src.read_bytes()).hexdigest()==SHA
    with ZipFile(src) as z:
        assert z.testzip() is None and len(z.namelist())==6
        d=pd.read_csv(z.open('draws.csv'),dtype={'region':str,'continent':str});r=json.load(z.open('receipt.json'))
    assert (len(d),r['source'],r['groups'])==(123840,161089,215)
    assert not d.duplicated(KEY+['endpoint','functional']).any()
    d=d[d.functional.isin(COMP)].copy();d[['tail','trait']]=d.endpoint.str.split('_',n=1,expand=True)
    assert set(d.trait)==set(TRAITS) and set(d['tail'])=={'low','high'}
    keys=KEY+['trait','functional'];v=['alpha','reference_full','reference_shared_mass','target_full','target_shared_mass','target_excess_mass','actual','supported_full_mass','supported_shared_mass','supported_excess_mass','predicted_lower','predicted_upper']
    p=d.pivot(index=keys,columns='tail',values=v)
    assert len(p)==46440 and p.notna().all().all()
    for col in ('alpha','supported_full_mass','supported_shared_mass','supported_excess_mass'):close(p[col].low,p[col].high)
    comp={}
    for name in COMP:
        t=p.xs(name,level='functional').sort_index();alpha=t['alpha'].low.to_numpy();mass=np.ones(len(t)) if name=='full' else alpha if name=='shared_mass' else 1-alpha
        support=t['supported_'+('full_mass' if name=='full' else name)].low.to_numpy();missing=mass-support;assert missing.min()>=-TOL;missing=np.maximum(missing,0.)
        f=t['reference_full'];s=t['reference_shared_mass'];q=f if name=='full' else s if name=='shared_mass' else f-s
        ref=vector(q.low.to_numpy(),q.high.to_numpy(),mass)
        q=t['actual'];act=vector(q.low.to_numpy(),q.high.to_numpy(),mass)
        q=t['target_full' if name=='full' else 'target_'+name];close(act,vector(q.low.to_numpy(),q.high.to_numpy(),mass))
        q=t['predicted_lower'];L=vector(q.low.to_numpy(),q.high.to_numpy(),support)
        q=t['predicted_upper'];close(q.low.to_numpy(),L[:,0]+missing);close(q.high.to_numpy(),L[:,2]+missing)
        rlo,rhi=interval(act,L,missing);clo,chi=interval(ref,L,missing)
        o=tv(ref,act);assert np.all(o<=chi+rhi+TOL) and np.all(o+TOL>=np.maximum(0,rlo-chi))
        norm=lambda x:np.divide(x,mass,out=np.full_like(x,np.nan),where=mass>1e-12)
        b=t.index.to_frame(index=False);b['component']=name;b['mass']=mass;b['missing_mass']=missing
        for col,a in [('observed_TV',o),('conditional_residual_lower',rlo),('conditional_residual_upper',rhi),('climate_composition_TV_lower',clo),('climate_composition_TV_upper',chi)]:b[col]=a;b[col+'_normalized']=norm(a)
        for i,state in enumerate(('low','middle','high')):
            for col,a in [('reference_mass',ref[:,i]),('target_mass',act[:,i]),('reference_transport_lower',L[:,i]),('reference_transport_upper',L[:,i]+missing),('observed_delta',act[:,i]-ref[:,i]),('conditional_delta_lower',act[:,i]-L[:,i]-missing),('conditional_delta_upper',act[:,i]-L[:,i])]:b[state+'_'+col]=a
        comp[name]=(b,ref,act,L,missing)
    f,s,x=[comp[k] for k in COMP];n=len(f[0]);assert n==15480
    for j in (1,2,3,4):close(f[j],s[j]+x[j])
    cols=KEY+['trait'];g=f[0][cols].copy()
    for name,c in zip(COMP,(f,s,x)):
        for col in ['mass','missing_mass','observed_TV','observed_TV_normalized','conditional_residual_lower','conditional_residual_upper','conditional_residual_lower_normalized','conditional_residual_upper_normalized','climate_composition_TV_lower','climate_composition_TV_upper']:
            g[name+'_'+col]=c[0][col].to_numpy()
    g['observed_joint_TV']=g.shared_mass_observed_TV+g.excess_mass_observed_TV
    g['observed_cancellation_TV']=g.observed_joint_TV-g.full_observed_TV
    g['observed_cancellation_share']=np.divide(g.observed_cancellation_TV,g.observed_joint_TV,out=np.full(n,np.nan),where=g.observed_joint_TV>1e-12)
    assert g.observed_cancellation_TV.min()>=-TOL
    g['conditional_joint_residual_lower']=g.shared_mass_conditional_residual_lower+g.excess_mass_conditional_residual_lower
    g['conditional_joint_residual_upper']=g.shared_mass_conditional_residual_upper+g.excess_mass_conditional_residual_upper
    assert np.all(g.conditional_joint_residual_lower+TOL>=g.full_conditional_residual_lower)
    g['additional_joint_residual_lower']=g.conditional_joint_residual_lower-g.full_conditional_residual_lower
    g['joint_nonzero_full_can_zero']=(g.conditional_joint_residual_lower>1e-10)&(g.full_conditional_residual_lower<=1e-10)
    c=pd.concat([comp[k][0] for k in COMP],ignore_index=True)
    k=[v for v in cols if v!='replicate'];nums=[v for v in g if v not in cols and v!='joint_nonzero_full_can_zero']
    q=g.groupby(k,as_index=False)[nums].mean();assert len(q)==7740
    q['joint_nonzero_full_can_zero']=(q.conditional_joint_residual_lower>1e-10)&(q.full_conditional_residual_lower<=1e-10)
    u=c.groupby(k+['component'],as_index=False)[[v for v in c if v not in cols+['component']]].mean();assert len(u)==23220
    sk=['species','comparison','scale','weight','domain','floor','trait'];sr=[]
    for key,a in q.groupby(sk,sort=True):
        row=dict(zip(sk,key),groups=len(a),full_positive=int((a.full_conditional_residual_lower>1e-10).sum()),joint_positive=int((a.conditional_joint_residual_lower>1e-10).sum()),hidden_joint_positive=int(a.joint_nonzero_full_can_zero.sum()))
        for col in nums:row[col+'_mean']=a[col].mean();row[col+'_median']=a[col].median()
        sr.append(row)
    summary=pd.DataFrame(sr)
    ck=['species','weight','domain','floor','trait'];cal=[]
    for key,a in q[q.scale.eq('TDWG3')].groupby(ck,sort=True):
        i=a[a.comparison.eq('introduced_vs_native')];n=a[a.comparison.eq('native_leave_region_out')]
        assert len(i) in (50,74) and len(n) in (40,37)
        row=dict(zip(ck,key),intro_regions=len(i),native_regions=len(n))
        for label in ('full_conditional','conditional_joint'):
            lo=label+'_residual_lower';hi=label+'_residual_upper'
            row[label+'_contrast_lower']=i[lo].mean()-n[hi].mean()
            row[label+'_contrast_upper']=i[hi].mean()-n[lo].mean()
        cal.append(row)
    cal=pd.DataFrame(cal);assert len(cal)==72
    out.mkdir(parents=True,exist_ok=True)
    for name,a in [('component_draws',c),('group_draws',g),('components',u),('groups',q),('summary',summary),('regional_calibration',cal)]:a.to_csv(out/(name+'.csv'),index=False)
    rec=dict(status='COMPLETE',source_sha256=SHA,source_rows=r['draw_rows'],source_records=r['source'],original_groups=r['groups'],component_draws=len(c),group_draws=len(g),component_rows=len(u),group_rows=len(q),summary_rows=len(summary),calibration_rows=len(cal),aggregate_only=True,retrospective=True,no_new_fit=True,causal=False,confidence_bounds=False)
    (out/'receipt.json').write_text(json.dumps(rec,indent=2)+'\n');print(json.dumps(rec))
    keep=(q.domain=='annual3')&(q.floor=='represented')&(q.weight=='record')&(q.comparison=='introduced_vs_native')&(q.scale=='all')
    print(q.loc[keep,['species','trait','full_observed_TV','shared_mass_observed_TV_normalized','excess_mass_observed_TV_normalized','full_climate_composition_TV_lower','full_climate_composition_TV_upper','full_conditional_residual_lower','full_conditional_residual_upper','conditional_joint_residual_lower','conditional_joint_residual_upper','observed_cancellation_share']].to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();test();run(a.source,a.out)
