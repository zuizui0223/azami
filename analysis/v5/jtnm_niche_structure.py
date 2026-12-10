"""Retrospective aggregate JTNM niche-structure diagnostic; no new fit."""
import argparse, hashlib, json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
SHA='ae5525166c3ffd2b64200ba7ba9014a644d5f1ad3cfbdc1b598a215e07597b86'
KEY=['species','comparison','scale','region','continent']
SPEC=['species','comparison','scale','weight','domain','bandwidth']
COLS=['climate_TV','trait_TV','conditional_climate_TV','matched_climate_TV','conditional_shift_lower_bound','climate_cancellation_TV','climate_alignment_ratio','conditional_trait_TV','matched_trait_TV','trait_cancellation_TV','balanced_joint_TV','ITV_trace_ratio','climate_trace_ratio','reference_niche_specialization_upper','target_niche_specialization_upper','conditional_shift_heterogeneity_upper']

def derive(d):
    a=d.copy();alpha=a.trait_common_mass
    a['climate_TV']=1-a.climate_common_mass;a['trait_TV']=1-alpha
    a['conditional_climate_TV']=a.trait_matched_mean_conditional_climate_TV
    a['matched_climate_TV']=a.trait_matched_marginal_climate_TV
    a['conditional_shift_lower_bound']=np.maximum(0,(a.climate_TV-a.trait_TV)/alpha)
    a['climate_cancellation_TV']=a.conditional_climate_TV-a.matched_climate_TV
    a['climate_alignment_ratio']=np.divide(a.matched_climate_TV,a.conditional_climate_TV,out=np.full(len(a),np.nan),where=a.conditional_climate_TV>1e-12)
    a['conditional_trait_TV']=a.climate_matched_mean_conditional_trait_TV
    a['matched_trait_TV']=a.climate_matched_marginal_trait_TV
    a['trait_cancellation_TV']=a.conditional_trait_TV-a.matched_trait_TV
    a['ITV_trace_ratio']=a.target_ITV_trace/a.reference_ITV_trace
    a['climate_trace_ratio']=a.target_climate_trace/a.reference_climate_trace
    assert min(a.reference_MI_bits.min(),a.target_MI_bits.min())>=-1e-10
    a['reference_niche_specialization_upper']=np.minimum(1,np.sqrt(np.maximum(a.reference_MI_bits,0)*np.log(2)/2))
    a['target_niche_specialization_upper']=np.minimum(1,np.sqrt(np.maximum(a.target_MI_bits,0)*np.log(2)/2))
    a['conditional_shift_heterogeneity_upper']=np.minimum(2,(a.reference_niche_specialization_upper+a.target_niche_specialization_upper)/np.sqrt(alpha))
    assert (a.conditional_shift_lower_bound<=a.conditional_climate_TV+1e-10).all()
    assert min(a.climate_cancellation_TV.min(),a.trait_cancellation_TV.min())>=-1e-10
    return a

def selftest():
    # Exact bound when unmatched phenotype mass separates and shared mark shifts.
    p=np.array([[.4,.0],[.2,.4],[.0,.0]])
    q=np.array([[.0,.4],[.0,.2],[.0,.4]])
    pt,qt=p.sum(1),q.sum(1);m=np.minimum(pt,qt);alpha=m.sum()
    tv=lambda x,y:np.abs(x-y).sum()/2
    cond=sum(m[i]/alpha*tv(p[i]/pt[i],q[i]/qt[i]) for i in np.flatnonzero(m))
    assert (tv(p.sum(0),q.sum(0))<=1-alpha+alpha*cond+1e-12)
    # Pinsker + Jensen under a common phenotype mixture.
    p=np.array([[.4,.1],[.1,.4]]);q=np.array([[.1,.2],[.2,.5]])
    def calc(x):
        w=x.sum(1);e=x.sum(0);k=x/w[:,None]
        mi=np.sum(x*np.log(x/np.outer(w,e)))
        assert sum(w[i]*tv(k[i],e) for i in range(len(w)))<=np.sqrt(mi/2)+1e-12
        return w,e,k,np.sqrt(mi/2)
    w,e,k,u=calc(p);v,f,l,b=calc(q);m=np.minimum(w,v);alpha=m.sum();m/=alpha
    heterogeneity=sum(m[i]*tv(l[i]-k[i],f-e) for i in range(len(m)))
    assert heterogeneity<=(u+b)/np.sqrt(alpha)+1e-12
    print('PASS common-phenotype mixture and Pinsker-Jensen bounds')

def run(src,out):
    assert hashlib.sha256(src.read_bytes()).hexdigest()==SHA
    with ZipFile(src) as z:
        assert z.testzip() is None
        d=pd.read_csv(z.open('metrics.csv'),dtype={'region':str,'continent':str});r=json.load(z.open('receipt.json'))
    assert (r['source'],r['groups'],r['metric_rows'])==(161089,215,5160)
    assert len(d)==5160 and len(d[KEY].drop_duplicates())==215 and not d.duplicated(KEY+['weight','replicate','domain','bandwidth']).any()
    np.testing.assert_allclose(d.joint_JS_bits,d.climate_JS_bits+d.trait_given_climate_JS_bits,atol=1e-10,rtol=0)
    a=derive(d)
    key=KEY+['weight','domain','bandwidth'];counts=a.groupby(key).size();assert np.all(counts.to_numpy()==np.where(counts.index.get_level_values('weight')=='depth16',4,1))
    q=a.groupby(key,as_index=False)[COLS].mean(); assert len(q)==215*3*2*2
    rows=[]
    for k,g in q.groupby(SPEC,sort=True):
        row=dict(zip(SPEC,k));row.update(groups=len(g),climate_TV_gt_trait_TV=int((g.climate_TV>g.trait_TV).sum()))
        for col in COLS:row['mean_'+col]=float(g[col].mean());row['median_'+col]=float(g[col].median())
        for x,y in [('climate_TV','trait_TV'),('climate_TV','balanced_joint_TV'),('climate_trace_ratio','ITV_trace_ratio')]:row['rho_'+x+'__'+y]=g[[x,y]].corr(method='spearman').iloc[0,1] if len(g)>1 else np.nan
        rows.append(row)
    s=pd.DataFrame(rows);out.mkdir(parents=True,exist_ok=True)
    q.to_csv(out/'groups.csv',index=False);s.to_csv(out/'summary.csv',index=False)
    (out/'receipt.json').write_text(json.dumps(dict(status='COMPLETE',archive_sha=SHA,records=r['source'],source_rows=len(a),group_rows=len(q),summary_rows=len(s),retrospective=True,aggregate_only=True,causal=False,pvalues=False),indent=2)+'\n')
    print('COMPLETE',len(a),len(q),len(s))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--self-test',action='store_true');p.add_argument('--source',type=Path);p.add_argument('--out',type=Path);a=p.parse_args()
    if a.self_test:selftest()
    else:run(a.source,a.out)
