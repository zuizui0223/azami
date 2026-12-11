"""Audit breadth vs frequency on original JTNM v0.3 aggregates; no new fit."""
import argparse, hashlib, json, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
SHA='b0a4a66079052ec857976f5e3dd07728c6c31260090bff649c9fe249f7578027'
KEY=['species','comparison','scale','region','continent','background','weight','adjustment']
LEVEL=['low','middle','high']

def audit(source,out):
    assert hashlib.sha256(source.read_bytes()).hexdigest()==SHA
    with zipfile.ZipFile(source) as z:
        assert z.testzip() is None
        s=pd.read_csv(z.open('states.csv'));p=pd.read_csv(z.open('partitions.csv'))
        receipt=json.load(z.open('receipt.json'))
    assert receipt['cohort']==161089 and len(s)==1152 and len(p)==128
    assert s.status.eq('descriptive').all() and not s.duplicated(KEY+['partition','state']).any()
    q=s[s.partition=='joint3'].copy()
    q[['chroma','angle','outline']]=q.state.str.split('|',expand=True)
    assert len(q)==864 and set(q.chroma)==set(LEVEL)
    q['frequency_delta']=q.target_state_mass-q.reference_state_mass
    q['log_frequency_ratio']=np.log(q.target_state_mass/q.reference_state_mass)
    q['log_trace_ratio']=np.log(q.conditional_breadth_ratio)
    q['log_hdr_ratio']=np.log(q.conditional_HDR_cell_ratio)
    q['matched_contribution']=q.matched_state_mass*q.conditional_breadth_delta
    q['symmetric_within_contribution']=(q.target_state_mass+q.reference_state_mass)/2*q.conditional_breadth_delta
    q['symmetric_frequency_contribution']=q.frequency_delta*(q.target_conditional_breadth+q.reference_conditional_breadth)/2
    groups=[];pairs=[];summaries=[];errs=[]
    for key,g in q.groupby(KEY,sort=True):
        meta=dict(zip(KEY,key));assert len(g)==27
        r=p[(p.partition=='joint3') & np.logical_and.reduce([p[k].eq(v) for k,v in meta.items()])].iloc[0]
        np.testing.assert_allclose(g[['reference_state_mass','target_state_mass','matched_state_mass']].sum(),1,atol=1e-10)
        v0=float(g.reference_state_mass@g.reference_conditional_breadth);v1=float(g.target_state_mass@g.target_conditional_breadth)
        w=float(g.matched_contribution.sum());a=float(g.symmetric_within_contribution.sum());b=float(g.symmetric_frequency_contribution.sum())
        errs.extend([abs(v0-r.reference_within_state_breadth),abs(v1-r.target_within_state_breadth),abs(w-r.matched_within_breadth_delta),abs(v1-v0-a-b)])
        # Each color category is evaluated over the same nine angle-outline contexts.
        # Equal context weights and the normalized minimum of conditional context
        # distributions across all three colors are both fixed sensitivities.
        g=g.set_index(['angle','outline','chroma']).sort_index()
        z=g.matched_state_mass.unstack('chroma')[LEVEL];h=z/z.sum(0)
        mw=h.min(axis=1);common=float(mw.sum());mw=mw/common
        wts={'equal_context':np.full(9,1/9),'common_context':mw.to_numpy()}
        tab={c:g[c].unstack('chroma')[LEVEL] for c in ['log_frequency_ratio','conditional_breadth_delta','log_trace_ratio','log_hdr_ratio']}
        for level in LEVEL:
            f=g.xs(level,level='chroma');m=float(f.matched_state_mass.sum());inc=float(f.matched_contribution.sum())
            row=dict(**meta,chroma=level,reference_mass=float(f.reference_state_mass.sum()),target_mass=float(f.target_state_mass.sum()),frequency_delta=float(f.frequency_delta.sum()),matched_mass=m,matched_breadth_contribution=inc,matched_mean_trace_delta=inc/m,share_of_matched_within_delta=inc/w if abs(w)>1e-12 else np.nan,common_context_mass=common)
            for name,v in wts.items():
                for k,t in tab.items():row[name+'_'+k]=float(v@t[level].to_numpy())
            groups.append(row)
        for hi,lo in [('high','low'),('high','middle'),('middle','low')]:
            delta={k:t[hi]-t[lo] for k,t in tab.items()}
            for (angle,outline),v in delta['log_frequency_ratio'].items():
                d={k:float(x.loc[(angle,outline)]) for k,x in delta.items()}
                pairs.append(dict(**meta,contrast=hi+'-'+lo,angle=angle,outline=outline,**d,more_enriched_less_trace_expansion=bool(v>0 and d['log_trace_ratio']<0),more_enriched_less_hdr_expansion=bool(v>0 and d['log_hdr_ratio']<0)))
        ss=dict(**meta,matched_within_delta=w,observed_within_delta=v1-v0,symmetric_within_delta=a,symmetric_frequency_delta=b,common_context_mass=common)
        for k in ['conditional_breadth_delta','log_trace_ratio','log_hdr_ratio']:
            ss['rho_frequency_'+k]=float(spearmanr(g.log_frequency_ratio,g[k]).statistic)
        summaries.append(ss)
    assert max(errs)<1e-9 and len(groups)==96 and len(pairs)==864 and len(summaries)==32
    out.mkdir(parents=True,exist_ok=True)
    for name,t in [('state_contributions',q),('color_summary',pd.DataFrame(groups)),('paired_contexts',pd.DataFrame(pairs)),('specifications',pd.DataFrame(summaries))]:t.to_csv(out/(name+'.csv'),index=False)
    (out/'receipt.json').write_text(json.dumps(dict(status='COMPLETE_AGGREGATE_AUDIT',source_sha256=SHA,source_cohort=161089,state_rows=len(q),color_rows=len(groups),pair_rows=len(pairs),specifications=len(summaries),max_replay_error=max(errs),no_new_fit=True,no_pvalues=True),indent=2)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();audit(a.source,a.out)
