"""Retrospective support audit for JTNM, frozen before new matched outcomes."""
import argparse
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment

SHA='ae5525166c3ffd2b64200ba7ba9014a644d5f1ad3cfbdc1b598a215e07597b86'
KEY=['species','comparison','scale','region','continent']
ARM=['native_leave_region_out','introduced_vs_native']
W=('observer','record')
H=(.6,1.2)
CAL=np.array([.15,.15,.10,np.log(2),np.log(2)])
COV=['climate_common_mass_annual3','climate_common_mass_flowering3','trait_common_mass_annual3','log_target_observers','log_reference_observers']
END=['balanced_joint_TV_annual3','balanced_joint_TV_flowering3','seasonal_minus_annual']
MIN_PAIRS=8

def assign(x,y):
    # Lexicographic cardinality then cost; at most 5 units per allowed edge.
    diff=np.abs(x[:,None,:]-y[None,:,:])/CAL
    ok=(diff<=1+1e-12).all(2)
    cost=np.sum(diff**2,axis=2)
    n,m=len(x),len(y)
    penalty=5*(min(n,m)+1)+1
    mat=np.full((n,m+n),penalty)
    mat[:,:m]=np.where(ok,cost,penalty*2)
    a,b=linear_sum_assignment(mat)
    pairs=[(int(i),int(j)) for i,j in zip(a,b) if j<m and ok[i,j]]
    return pairs,ok,diff

def selftest():
    x=np.zeros((2,5)); y=np.zeros((2,5)); x[1,0]=.15; y[1,0]=-.15
    pairs,ok,diff=assign(x,y)
    assert len(pairs)==2 and set(pairs)=={(0,1),(1,0)}
    assert len(assign(x,y+10)[0])==0
    assert len(assign(x[:0],y)[0])==0
    assert len(assign(x,y[:0])[0])==0
    print('PASS cardinality priority, impossible and empty matches')

def load(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==SHA
    with ZipFile(path) as z:
        assert z.testzip() is None and set(z.namelist())=={'metrics.csv','summary.csv','support.csv','receipt.json'}
        d=pd.read_csv(z.open('metrics.csv'),dtype={'region':str,'continent':str})
        s=pd.read_csv(z.open('support.csv'),dtype={'region':str,'continent':str})
        r=json.load(z.open('receipt.json'))
    assert (r['source'],r['groups'],r['metric_rows'])==(161089,215,5160)
    assert len(d)==5160 and len(d[KEY].drop_duplicates())==215
    assert not d.duplicated(KEY+['weight','replicate','domain','bandwidth']).any() and not s.duplicated(KEY).any()
    np.testing.assert_allclose(d.joint_JS_bits,d.trait_JS_bits+d.climate_given_trait_JS_bits,atol=1e-10,rtol=0)
    np.testing.assert_allclose(d.joint_JS_bits,d.climate_JS_bits+d.trait_given_climate_JS_bits,atol=1e-10,rtol=0)
    x=d[(d.scale=='TDWG3')&d.weight.isin(W)].copy(); assert (x.replicate==-1).all()
    vals=['balanced_joint_TV','IPF_status','climate_common_mass','trait_common_mass','IPF_reference_max_ratio','IPF_target_max_ratio']
    k=KEY+['weight','bandwidth']; a=x[x.domain=='annual3'][k+vals].rename(columns={c:c+'_annual3' for c in vals}); b=x[x.domain=='flowering3'][k+vals].rename(columns={c:c+'_flowering3' for c in vals})
    q=a.merge(b,on=k,validate='one_to_one',how='outer',indicator=True); assert q._merge.eq('both').all();q=q.drop(columns='_merge')
    q=q.merge(s[KEY+['reference_records','target_records','reference_observers','target_observers','shared_observers']],on=KEY,validate='many_to_one',how='left')
    assert len(q)==201*4 and q[['reference_observers','target_observers']].notna().all().all()
    np.testing.assert_allclose(q.trait_common_mass_annual3,q.trait_common_mass_flowering3,rtol=0,atol=1e-10)
    q['log_target_observers']=np.log(q.target_observers);q['log_reference_observers']=np.log(q.reference_observers)
    q['seasonal_minus_annual']=q[END[1]]-q[END[0]]
    q['both_balanced']=q.IPF_status_annual3.eq('balanced')&q.IPF_status_flowering3.eq('balanced')
    for sp,n,i in [('Cirsium arvense',40,50),('Cirsium vulgare',37,74)]:
        assert all(len(q[(q.species==sp)&(q.comparison==arm)])==4*c for arm,c in zip(ARM,[n,i]))
    return q

def summarize(vals,meta):
    vals=np.asarray(vals,float)
    row=dict(**meta,pairs=len(vals),status='descriptive' if len(vals)>=MIN_PAIRS else 'insufficient_pairs')
    if len(vals)>=MIN_PAIRS:
        leave=(vals.sum()-vals)/(len(vals)-1)
        row.update(mean=float(vals.mean()),median=float(np.median(vals)),positive=int((vals>0).sum()),negative=int((vals<0).sum()),zero=int((vals==0).sum()),leave_one_min=float(leave.min()),leave_one_max=float(leave.max()))
    return row

def run(path,out):
    q=load(path);support=[];matches=[];scores=[];primary={}
    for (sp,w,h),g in q.groupby(['species','weight','bandwidth'],sort=True):
        meta=dict(species=sp,weight=w,bandwidth=h)
        a,b=[g[g.comparison==arm].sort_values(['region','continent']).reset_index(drop=True) for arm in ARM]
        aa,bb=[t[t.both_balanced].reset_index(drop=True) for t in (a,b)]
        pairs,ok,diff=assign(aa[COV].to_numpy(),bb[COV].to_numpy())
        row=dict(**meta,native_total=len(a),intro_total=len(b),native_annual_balanced=int(a.IPF_status_annual3.eq('balanced').sum()),intro_annual_balanced=int(b.IPF_status_annual3.eq('balanced').sum()),native_seasonal_balanced=int(a.IPF_status_flowering3.eq('balanced').sum()),intro_seasonal_balanced=int(b.IPF_status_flowering3.eq('balanced').sum()),native_both_balanced=len(aa),intro_both_balanced=len(bb),allowed_edges=int(ok.sum()),native_any_match=int(ok.any(1).sum()),intro_any_match=int(ok.any(0).sum()),matched_pairs=len(pairs),native_unmatched=len(a)-len(pairs),intro_unmatched=len(b)-len(pairs))
        support.append(row)
        ids=[];delta=[]
        for i,j in pairs:
            u,v=aa.iloc[i],bb.iloc[j]; ids.append((u.region,u.continent,v.region,v.continent));delta.append([v[c]-u[c] for c in END]);matches.append(dict(**meta,native_region=u.region,native_continent=u.continent,intro_region=v.region,intro_continent=v.continent,**{c+'_absdiff':float(abs(u[c]-v[c])) for c in COV}))
        if w=='observer' and h==.6:primary[sp]=ids
        delta=np.asarray(delta).reshape(-1,len(END))
        for e,val in zip(END,delta.T):scores.append(summarize(val,dict(**meta,endpoint=e,roster='specification_specific')))
    for sp,ids in primary.items():
        for (w,h),g in q[q.species==sp].groupby(['weight','bandwidth'],sort=True):
            a,b=[g[g.comparison==arm].set_index(['region','continent']) for arm in ARM]
            delta=[];bad=0;outside=0
            for ar,ac,br,bc in ids:
                u,v=a.loc[(ar,ac)],b.loc[(br,bc)]
                if not (u.both_balanced and v.both_balanced):bad+=1;continue
                if not np.all(np.abs(u[COV].to_numpy(float)-v[COV].to_numpy(float))<=CAL+1e-12):outside+=1;continue
                delta.append([v[c]-u[c] for c in END])
            delta=np.asarray(delta).reshape(-1,len(END))
            for e,val in zip(END,delta.T):scores.append(summarize(val,dict(species=sp,weight=w,bandwidth=h,endpoint=e,roster='primary_replay',original_pairs=len(ids),IPF_failed_pairs=bad,caliper_failed_pairs=outside)))
    out.mkdir(parents=True,exist_ok=True)
    for n,v in [('support',support),('matches',matches),('contrasts',scores)]:pd.DataFrame(v).to_csv(out/(n+'.csv'),index=False)
    receipt=dict(status='COMPLETE',source_sha256=SHA,regional_groups=201,metric_rows=5160,calipers=dict(zip(COV,CAL.tolist())),minimum_pairs=MIN_PAIRS,aggregate_only=True,matching_outcome_blind=True,causal=False,formal_inference=False)
    (out/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    print(pd.DataFrame(support).to_string(index=False));print(pd.DataFrame(scores).to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--self-test',action='store_true');p.add_argument('--source',type=Path);p.add_argument('--out',type=Path);a=p.parse_args()
    if a.self_test:selftest()
    else:run(a.source,a.out)
