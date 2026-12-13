"""Published experimental summary-statistic calculation and aggregate-only sensitivity.
No sex, stage or ancestry labels inferred. No private source restoration or model refit.
"""
import argparse, hashlib, json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy.stats import f as f_dist
PINS={
16650829757:'1036c22070de6cd1a64e1d20e910b0106d1077e833fe4874645020e65963b500',
16650727919:'724708b4c13e00f1fc97c8d0d0b9f4dba1042c84e91d92219029bf4a992ecf51',
16650633359:'cdabad1517574d6ba2b8f719f19ae2aa0763aaec9395acfe8908c0888ea6310f',
16650388828:'6c8816a724a66194a4b6516929c360975f43062de4be29af4e2c4fee3b011fd6'}
# Hodgins et al. 2020, Table 1. Rounded printed F statistics, all df=(1,34).
# Blank interactions not reported; never impute zero.
TABLE=[('Flowering day',.24,.062,None),('SLA',3.38,.59,None),('Leaves t1-t0',.29,1.33,None),('Height t1',2.36,.02,None),('Max leaf area t3',.28,2.93,None),('Shoots t4',1.11,1.13,None),('Height t4',.08,2.84,None),('Flowers (head number)',.01,11.17,None),('Above biomass',.02,3.92,None),('Below biomass',4.56,.04,4.42),('Max leaf area t1',3.92,.19,4.00),('Stem diameter t4',6.85,5.86,None),('Leaves t4',8.30,7.00,None)]
def experimental():
    rows=[]
    for trait,*values in TABLE:
        for effect,F in zip(('range','latitude','range:latitude'),values):
            rows.append(dict(doi='10.1016/j.xplc.2020.100116',table='1',trait=trait,effect=effect,
                reported_F=F,df1=1 if F is not None else None,df2=34 if F is not None else None,
                partial_eta2=F/(F+34) if F is not None else None,
                approximate_p=f_dist.sf(F,1,34) if F is not None else None,
                status='derived_from_rounded_F' if F is not None else 'not_reported'))
    return pd.DataFrame(rows)
def bounds(p,q):
    assert np.all(p>=-1e-12) and np.all(q>=-1e-12)
    np.testing.assert_allclose([p.sum(),q.sum()],1,atol=1e-12)
    tv=.5*abs(p-q).sum()
    # Common two-class mixture with invariant class-conditional marginal profiles:
    # TV(P,Q)=abs(piQ-piP)*TV(Pclass0,Pclass1) <= abs(piQ-piP).
    # Separately, Q=(1-eps)P+eps R gives nonnegative R iff eps>=max(1-Q/P).
    nz=p>0
    eps=max(0.,float(np.max(1-q[nz]/p[nz],initial=0)))
    if eps>1e-12:
        r=(q-(1-eps)*p)/eps
        assert r.min()>-1e-10 and abs(r.sum()-1)<1e-10
        np.testing.assert_allclose((1-eps)*p+eps*r,q,atol=1e-12)
    assert eps+1e-12>=tv
    return tv,eps

def run(source,out):
    out.mkdir(exist_ok=True,parents=True)
    a=[];members=0
    for aid,h in PINS.items():
        p=source/f'github-actions-artifact-{aid}.zip'
        assert hashlib.sha256(p.read_bytes()).hexdigest()==h
        with ZipFile(p) as z:
            assert z.testzip() is None;members+=len(z.namelist())
            a.append(pd.read_csv(z.open('policy_predictions.csv')))
    data=pd.concat(a,ignore_index=True);assert len(data)==240
    keys=['species','weight','arm','model']
    rows=[];summary=[]
    for k,g in data.groupby(keys):
        assert len(g)==6 and g.endpoint.is_unique
        a=g.set_index('endpoint');group=[]
        for trait in ('angle','chroma','outline'):
            l,h=a.loc[['low20_'+trait,'high20_'+trait],['predicted','observed']].to_numpy()
            p=np.array([l[0],1-l[0]-h[0],h[0]]);q=np.array([l[1],1-l[1]-h[1],h[1]])
            tv,eps=bounds(p,q)
            r=dict(zip(keys,k));r.update(trait=trait,n=int(g.records.iloc[0]),
             predicted_low=p[0],predicted_middle=p[1],predicted_high=p[2],observed_low=q[0],observed_middle=q[1],observed_high=q[2],
             tv_lower_bound=tv,proportional_mixture_min=eps)
            for contrast in (.10,.25,.50,1.0):r['required_class_weight_shift_if_TV_'+str(contrast)]=tv/contrast
            group.append(r);rows.append(r)
        d=dict(zip(keys,k));d.update(max_marginal_TV=max(r['tv_lower_bound'] for r in group),
            max_proportional_mixture_min=max(r['proportional_mixture_min'] for r in group))
        summary.append(d)
    d=pd.DataFrame(rows);s=pd.DataFrame(summary);e=experimental();assert len(d)==120 and len(s)==40 and len(e)==39 and e.reported_F.notna().sum()==28
    d.to_csv(out/'mixture_sensitivity.csv',index=False);s.to_csv(out/'mixture_all_traits.csv',index=False);e.to_csv(out/'published_F_effect_sizes.csv',index=False)
    rec=dict(archive_pins=PINS,zip_members_checked=members,original_rows=len(data),marginal_rows=len(d),summary_rows=len(s),published_reported_F_rows=int(e.reported_F.notna().sum()),output_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(out.glob('*.csv'))},limitations='Point-estimate algebra; no observed sex/stage, no fitted mixture, no joint distributions, no new intervals. F-derived p values approximate, no new tests of image traits.')
    (out/'receipt.json').write_text(json.dumps(rec,indent=2)+'\n');print(json.dumps(rec,indent=2))
    print(d.query('arm=="introduced" and model=="annual_calendar_monthly"')[['species','weight','trait','tv_lower_bound','proportional_mixture_min','required_class_weight_shift_if_TV_0.25']].to_string(index=False))
    print(e.query('trait in ["Flowering day","Flowers (head number)","Leaves t4","Stem diameter t4"] and reported_F==reported_F')[['trait','effect','reported_F','partial_eta2','approximate_p']].to_string(index=False))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('out',type=Path);a=p.parse_args();run(a.source,a.out)
