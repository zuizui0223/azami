"""Part II: directional climate breadth from PR255 aggregate covariance."""
import argparse, hashlib, json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd

SHA='4aa3992e0f36a28879fa396840e7980b967a8278f17ff5734e1deee15a802c5c'
AXES=['chelsa_bio12','chelsa_bio01','chelsa_bio04','chelsa_bio15','chelsa_rsds_mean']
KEY=['species','comparison','scale','region','continent','background','weight','adjustment']
TOL=1e-8
IDX=3
COMPS=['within_TDWG3','between_TDWG3_within_TDWG1','between_TDWG1','total']

def metrics(d):
    val,vec=np.linalg.eigh(d)
    tr=float(np.trace(d));diag=np.diag(d)
    ep=float(np.maximum(val,0).sum());en=float(-np.minimum(val,0).sum())
    np.testing.assert_allclose(tr,ep-en,atol=TOL,rtol=0)
    identified=bool(val[-1]>TOL and val[-1]-val[-2]>TOL)
    v=vec[:,-1] if identified else None
    out=dict(trace5_delta=tr,trace4_excluding_BIO15_delta=float(tr-diag[IDX]),
        positive_eigensum=ep,negative_eigensum=en,positive_dimensions=int((val>TOL).sum()),negative_dimensions=int((val<-TOL).sum()),
        mixed_sign=bool(val[0]<-TOL and val[-1]>TOL),leading_direction_identified=identified,
        leading_BIO15_squared_alignment=float(v[IDX]**2) if identified else np.nan)
    out.update({'eigenvalue_'+str(i+1):float(x) for i,x in enumerate(val)})
    out.update({'delta_'+k:float(x) for k,x in zip(AXES,diag)})
    return out,v

def selftest():
    d=np.diag([-2.,-.5,0.,4.,1.]);r,v=metrics(d)
    assert r['positive_dimensions']==2 and r['negative_dimensions']==2 and r['mixed_sign']
    np.testing.assert_allclose([r['trace5_delta'],r['trace4_excluding_BIO15_delta'],r['leading_BIO15_squared_alignment']],[2.5,-1.5,1.])
    q,_=np.linalg.qr(np.random.default_rng(60).normal(size=(5,5)))
    z,_=metrics(q@d@q.T)
    np.testing.assert_allclose([z['eigenvalue_'+str(i+1)] for i in range(5)],np.diag(d)[np.argsort(np.diag(d))],atol=TOL)
    assert metrics(np.eye(5))[1] is None

def run(src,out):
    selftest();assert hashlib.sha256(src.read_bytes()).hexdigest()==SHA
    with ZipFile(src) as z:
        assert z.testzip() is None and len(z.namelist())==7
        r=json.load(z.open('receipt.json'));c=pd.read_csv(z.open('covariance.csv'));m=pd.read_csv(z.open('masses.csv'))
    assert r['status']=='COMPLETE' and r['source']==161089 and len(c)==59520 and len(m)==992
    k=KEY+['kind','label','component'];assert not c.duplicated(k+['variable1','variable2']).any()
    assert not m.duplicated(KEY+['kind','label']).any()
    np.testing.assert_allclose(c.target-c.reference,c.delta,rtol=0,atol=TOL)
    # Rebuild complete symmetric matrices, preserving all original components.
    mat={};rows=[];leading={};err=0.
    for key,g in c.groupby(k,sort=True):
        assert len(g)==15
        a=np.zeros((5,5));b=a.copy()
        for row in g.itertuples(index=False):
            i,j=AXES.index(row.variable1),AXES.index(row.variable2)
            a[i,j]=a[j,i]=row.reference;b[i,j]=b[j,i]=row.target
        assert min(np.linalg.eigvalsh(a).min(),np.linalg.eigvalsh(b).min())>=-TOL
        mat[key]=(a,b);result,v=metrics(b-a);rows.append(dict(zip(k,key),**result))
        if key[-3:-1]==('summary','common_phenotype'):leading[key[:len(KEY)]+(key[-1],)]=v
    assert len(mat)==3968
    for key,(a,b) in mat.items():
        if key[-1]=='total':
            e=np.stack([mat[key[:-1]+(j,)] for j in COMPS[:3]]).sum(0)
            err=max(err,float(np.max(np.abs(e-np.stack([a,b])))))
            np.testing.assert_allclose(e,np.stack([a,b]),rtol=0,atol=TOL)
    d=pd.DataFrame(rows);q=[]
    for key,g in d[(d.kind=='state')&(d.label!='all')].groupby(KEY+['component'],sort=True):
        assert len(g)==27
        w=m[(m.kind=='state')&(m.label!='all')].copy()
        for col,val in zip(KEY,key[:-1]):w=w[w[col]==val]
        assert len(w)==27
        w=w.set_index('label');mass=np.minimum(w.reference_mass,w.target_mass);alpha=mass.sum();mass/=alpha
        s0,s1=mat[key[:-1]+('summary','common_phenotype',key[-1])]
        x=sum(mass.loc[t]*mat[key[:-1]+('state',t,key[-1])][0] for t in g.label)
        y=sum(mass.loc[t]*mat[key[:-1]+('state',t,key[-1])][1] for t in g.label)
        np.testing.assert_allclose([x,y],[s0,s1],rtol=0,atol=TOL)
        v=leading[key];proj=[]
        for t in g.label:
            a,b=mat[key[:-1]+('state',t,key[-1])]
            proj.append(float(v@(b-a)@v) if v is not None else np.nan)
        g=g.copy();g['projection_on_summary_leading_direction']=proj;g['common_state_weight']=g.label.map(mass)
        if v is not None:np.testing.assert_allclose(g.common_state_weight@g.projection_on_summary_leading_direction,v@(s1-s0)@v,atol=TOL,rtol=0)
        q.append(g)
    s=pd.concat(q,ignore_index=True);assert len(s)==3456
    summary=[]
    for key,g in s.groupby(KEY+['component'],sort=True):
        r=dict(zip(KEY+['component'],key));assert len(g)==27
        for col in ['trace5_delta','trace4_excluding_BIO15_delta','delta_chelsa_bio15','projection_on_summary_leading_direction']:
            r[col+'_positive']=int((g[col]>TOL).sum());r[col+'_negative']=int((g[col]<-TOL).sum());r[col+'_defined']=int(g[col].notna().sum());r[col+'_min']=g[col].min();r[col+'_max']=g[col].max()
        r['mixed_sign_states']=int(g.mixed_sign.sum());r['all_states']=27
        summary.append(r)
    a=pd.DataFrame(summary);assert len(a)==128
    out.mkdir(parents=True,exist_ok=True)
    for n,v in [('matrix_metrics',d),('state_projections',s),('state_summary',a)]:v.to_csv(out/(n+'.csv'),index=False)
    rec=dict(status='COMPLETE',source_sha256=SHA,source_records=161089,source_covariance_rows=len(c),matrix_rows=len(d),state_rows=len(s),summary_rows=len(a),max_component_replay_error=err,tolerance=TOL,source_free_tests='PASS',no_new_fit=True,aggregate_only=True,causal=False)
    (out/'receipt.json').write_text(json.dumps(rec,indent=2)+'\n')
    keep=d.comparison.eq('introduced_vs_native')&d.adjustment.eq('common_availability')&d.kind.eq('summary')&d.label.eq('common_phenotype')
    fields=['species','background','weight','component','trace5_delta','trace4_excluding_BIO15_delta','delta_chelsa_bio15','positive_eigensum','negative_eigensum','positive_dimensions','negative_dimensions','leading_BIO15_squared_alignment']
    print(d[keep][fields].to_string(index=False));print(a[a.comparison.eq('introduced_vs_native')&a.adjustment.eq('common_availability')].to_string(index=False));print(json.dumps(rec))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();run(a.source,a.out)
