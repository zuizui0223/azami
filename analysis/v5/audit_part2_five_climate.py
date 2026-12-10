"""Reconstruct full/common/excess phenotype simplex bounds from PR259 aggregates."""
import argparse, hashlib, json, zipfile
from pathlib import Path
import numpy as np
import pandas as pd

SHA='d0ab6fc740760cad55b0b826bd965eeb6d6b78e0fd06842572e61e6de199db2a'
PREV='4ebadd672bce37951996c29155e0ca98f64dbc9baa27a9aca7f4dfd6575232b9'
KEY=['species','comparison','scale','region','continent','background','weight']
DESIGN=KEY+['resolution','measure','representation']
K=DESIGN+['floor']
TOL=1e-8

def load(p,sha):
    assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
    with zipfile.ZipFile(p) as z:
        assert z.testzip() is None
        rec=json.loads(z.read('receipt.json'))
        tables={n[:-4]:pd.read_csv(z.open(n),dtype={'region':str,'continent':str}) for n in z.namelist() if n.endswith('.csv')}
    assert rec['status']=='COMPLETE' and rec['source']==161089
    assert {k:len(v) for k,v in tables.items()}==rec['rows']
    return rec,tables

def run(source,previous,out):
    r,a=load(source,SHA);_,b=load(previous,PREV)
    assert r['complete_conditions']==480
    t=a['transport'];s=a['support'];j=a['joint_tv'];errs={}
    assert len(t)==138240 and len(s)==480 and len(j)==960
    def check(name,x,y):
        err=float(np.max(np.abs(np.asarray(x,float)-np.asarray(y,float)),initial=0.))
        assert err<TOL,(name,err);errs[name]=max(err,errs.get(name,0.))
    assert not t.duplicated(K+['functional','endpoint']).any()
    assert not s.duplicated(DESIGN).any() and not j.duplicated(K).any()
    assert s.status.eq('complete').all()
    assert np.isfinite(t.select_dtypes(include=np.number)).all().all()
    check('residual_lower',t.residual_lower,t.actual-t.predicted_upper)
    check('residual_upper',t.residual_upper,t.actual-t.predicted_lower)
    assert (t.predicted_lower<=t.predicted_upper+TOL).all()
    w=t.pivot(index=K+['endpoint'],columns='functional',values='actual').reset_index()
    al=t[t.functional=='full'][K+['endpoint','alpha','supported_target_mass','predicted_lower','predicted_upper']]
    w=w.merge(al,on=K+['endpoint'],validate='one_to_one')
    check('actual_mixture',w.full,w.shared+w.excess)
    check('actual_covariance',w.covariance,w.alpha*w.full-w.shared)
    check('missing_mass_width',w.predicted_upper-w.predicted_lower,1-w.supported_target_mass)
    # Recover each joint and marginal simplex, with known-mass sums.
    x=t[t.endpoint.str.startswith('joint:')].copy()
    x[['chroma','angle','outline']]=x.endpoint.str.removeprefix('joint:').str.split(':',expand=True)
    for trait in ('chroma','angle','outline'):
        c=x.groupby(K+['functional',trait],sort=True)[['reference_frequency','actual','predicted_lower']].sum().reset_index()
        c['endpoint']=trait+':'+c.pop(trait)
        m=t[t.endpoint.str.startswith(trait+':')].merge(c,on=K+['functional','endpoint'],suffixes=('','_joint'),validate='one_to_one')
        for col in ('reference_frequency','actual'):check(trait+'_'+col,m[col],m[col+'_joint'])
        m=m[m.functional!='covariance'];check(trait+'_known',m.predicted_lower,m.predicted_lower_joint)
    groups=[]
    for key,g in x[x.functional!='covariance'].groupby(K+['functional'],sort=True):
        assert len(g)==27
        actual=g.actual.to_numpy();known=g.predicted_lower.to_numpy();mass=float(actual.sum());missing=mass-float(known.sum())
        assert missing>=-TOL and mass>=-TOL
        missing=max(0.,missing);check('simplex_width',g.predicted_upper-g.predicted_lower,missing)
        low=float(np.maximum(known-actual,0.).sum())
        high=max(float(.5*np.abs(actual-known-missing*np.eye(27)[i]).sum()) for i in range(27))
        assert -TOL<=low<=high+TOL and high<=mass+TOL
        h=g.iloc[0];row=dict(zip(K+['functional'],key))
        row.update(mass=mass,missing_mass=missing,known_fraction=(1-missing/mass if mass>TOL else np.nan),
                   lower_TV_mass=low,upper_TV_mass=high,lower_TV=(low/mass if mass>TOL else np.nan),upper_TV=(high/mass if mass>TOL else np.nan))
        groups.append(row)
    g=pd.DataFrame(groups);assert len(g)==2880
    m=g[g.functional=='full'].merge(j,on=K,validate='one_to_one',suffixes=('','_old'))
    for c in ('lower_TV','upper_TV'):check('original_joint_'+c,m[c],m[c+'_old'])
    # Required mean conditional frequency on unrepresented target climate
    # for the scalar full-frequency equation to hold. Not inferred frequency.
    e=t[t.functional=='full'].copy();e['missing_mass']=1-e.supported_target_mass
    e['required_unsupported_frequency']=(e.actual-e.predicted_lower)/e.missing_mass.where(e.missing_mass>TOL)
    e['compatible']=((e.residual_lower<=TOL)&(e.residual_upper>=-TOL))
    ok=e.missing_mass>TOL
    assert (e.loc[ok,'compatible'].to_numpy()==e.loc[ok,'required_unsupported_frequency'].between(-TOL/e.loc[ok,'missing_mass'],1+TOL/e.loc[ok,'missing_mass']).to_numpy()).all()
    # For known mass, actual event-frequency equality reduces to original residual.
    check('required_frequency',e.loc[ok,'actual'],e.loc[ok,'predicted_lower']+e.loc[ok,'missing_mass']*e.loc[ok,'required_unsupported_frequency'])
    # independent replay of PR258 exact recorded marginals and BIO15 thresholds.
    bs=b['strata'];bs=bs[bs.scenario=='full'].groupby(KEY+['adjustment','trait','level'])[['reference_joint_mass','target_joint_mass']].sum().reset_index()
    q=a['marginal_replay'].merge(bs,on=KEY+['adjustment','trait','level'],validate='one_to_one');assert len(q)==288
    for arm in ('reference','target'):check('PR258_'+arm,q[arm+'_frequency'],q[arm+'_joint_mass'])
    q=a['threshold_replay'].merge(b['thresholds'].query('scenario=="full"'),on=KEY+['adjustment'],validate='one_to_one',suffixes=('','_old'));assert len(q)==32
    for c in ('q05','q50','q95','reference_low','reference_high','target_low','target_high'):check('PR258_'+c,q[c],q[c+'_old'])
    q=a['D1_replay'].merge(b['D1_replay'],on=KEY,validate='one_to_one',suffixes=('','_old'));assert len(q)==16
    for c in a['D1_replay'].select_dtypes(include=np.number):check('D1_'+c,q[c],q[c+'_old'])
    # Group all full endpoints, not just the focal high chroma.
    su=e.groupby(['species','comparison','resolution','measure','representation','floor','endpoint'],sort=True).agg(
        conditions=('actual','size'),positive=('residual_lower',lambda x:int((x>TOL).sum())),negative=('residual_upper',lambda x:int((x<-TOL).sum())),
        min_lower=('residual_lower','min'),max_upper=('residual_upper','max'),min_support=('supported_target_mass','min'),max_support=('supported_target_mass','max'),
        min_required=('required_unsupported_frequency','min'),max_required=('required_unsupported_frequency','max')).reset_index()
    out.mkdir(parents=True,exist_ok=True)
    for name,tab in [('simplex_component_bounds',g),('missing_frequency',e),('endpoint_summary',su)]:tab.to_csv(out/(name+'.csv'),index=False)
    rec=dict(source_SHA256=SHA,PR258_SHA256=PREV,source_observations=161089,rows={'simplex_component_bounds':len(g),'missing_frequency':len(e),'endpoint_summary':len(su)},errors=errs,retrospective=True,no_new_raw_fit=True,algebraic_bounds_not_CIs=True)
    (out/'receipt.json').write_text(json.dumps(rec,indent=2)+'\n');print(json.dumps(rec,indent=2))
    sel=g.query('floor=="represented" and functional=="shared" and measure=="D1_PC3" and representation in ["original5","PC5"]')
    print(sel.groupby(['species','comparison','resolution','representation'])[['lower_TV','upper_TV','mass']].agg(['min','max']).round(6).to_string())

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('previous',type=Path);p.add_argument('--out',required=True,type=Path);a=p.parse_args();run(a.source,a.previous,a.out)
