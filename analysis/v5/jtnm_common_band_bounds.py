"""Conservative common absolute climate-band bounds from PR256 aggregates."""
import argparse,hashlib,json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy.optimize import linprog
SHA='58be8e243b1f3bb63f4f3ce0ed47e3945ba7c00e0c12cdd6707296a87de28ed9'
KEY=['species','comparison','scale','region','continent','background','weight','adjustment','variable']
TRAITS=('chroma','angle','outline'); LEVELS=('low','middle','high'); BANDS=LEVELS
EPS=1e-9

def cdf_bound(cut,closed,statements,mu,var,anchor,ss_low,ss_high):
    # statements: (x, closed, lower, upper), CDF left/right order.
    key=(cut,int(closed));lo,hi=0.,1.
    for x,c,a,b in statements:
        point=(x,int(c))
        if point<=key:lo=max(lo,a)
        if point>=key:hi=min(hi,b)
    # Cantelli is conservative for both strict and inclusive variants.
    if cut<mu:hi=min(hi,var/(var+(mu-cut)**2))
    if cut>mu:lo=max(lo,(cut-mu)**2/(var+(cut-mu)**2))
    # Markov for squared signed deviations around the archived native center.
    if cut<anchor:hi=min(hi,ss_low/(anchor-cut)**2)
    if cut>anchor:lo=max(lo,1-ss_high/(cut-anchor)**2)
    assert lo<=hi+EPS,(key,lo,hi)
    return max(0.,lo-EPS),min(1.,hi+EPS)

def state_bounds(row,arm,L,H):
    # P(Y < native state q05), P(Y > native state q95) known exactly.
    v=lambda name:float(row[arm+'_'+name]);s=[(float(row.reference_record_q05),False,v('record_low_tail'),v('record_low_tail')),(float(row.reference_record_q95),True,1-v('record_high_tail'),1-v('record_high_tail'))]
    for q,a in [('q05',.05),('q50',.5),('q95',.95)]:
        x=v('record_'+q);s.extend([(x,False,0.,a),(x,True,a,1.)])
    args=(s,v('mean'),max(0.,v('record_centered_variance')),v('native_center'),v('record_anchor_low'),v('record_anchor_high'))
    l,u=cdf_bound(L,False,*args);a,b=cdf_bound(H,True,*args)
    return np.array([[l,u],[0.,1.],[1-b,1-a]])

def solve_spec(x,whole,arm,p):
    L,H=float(whole.reference_record_q05),float(whole.reference_record_q95)
    assert L<=H
    lo=float(whole[arm+'_record_low_tail']);hi=float(whole[arm+'_record_high_tail']);band=np.array([lo,1-lo-hi,hi]);assert np.all(band>=-EPS)
    bounds=np.stack([state_bounds(row,arm,L,H) for _,row in x.iterrows()])*p[:,None,None]
    A=np.vstack((np.kron(np.eye(27),np.ones((1,3))),np.tile(np.eye(3),(1,27))))
    b=np.r_[p,band];bd=bounds.reshape(81,2)
    def opt(c):
        r=linprog(np.asarray(c).ravel(),A_eq=A,b_eq=b,bounds=bd,method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9});assert r.success,r.message
        assert np.max(np.abs(A@r.x-b))<1e-7
        return float(r.fun)
    opt(np.zeros(81))
    def interval(c):return opt(c),-opt(-np.asarray(c))
    return band,bounds,interval

def run(source,out):
    assert hashlib.sha256(source.read_bytes()).hexdigest()==SHA
    with ZipFile(source) as z:
        assert z.testzip() is None
        r=json.load(z.open('receipt.json'));d=pd.read_csv(z.open('direction.csv'));m=pd.read_csv(z.open('masses.csv'))
    assert r['source']==161089 and len(d)==1984 and len(m)==992
    k=KEY[:-1]+['kind','label'];assert not d.duplicated(KEY+['kind','label']).any() and not m.duplicated(k).any()
    x=d[d.kind=='state'].merge(m,on=k,suffixes=('','_p'),validate='many_to_one');rows=[];support=[];full=[]
    for key,g in x.groupby(KEY,sort=True):
        meta=dict(zip(KEY,key));whole=g[g.label=='all'].iloc[0];s=g[g.label!='all'].sort_values('label');assert len(s)==27
        p,q=s.reference_mass_p.to_numpy(),s.target_mass_p.to_numpy();np.testing.assert_allclose([p.sum(),q.sum()],[1,1],atol=EPS,rtol=0)
        labels=np.array([v.split(':') for v in s.label]);assert labels.shape==(27,3)
        bn,boundn,fn=solve_spec(s,whole,'reference',p);bi,boundi,fi=solve_spec(s,whole,'target',q)
        common=np.minimum(bn,bi);alpha=common.sum();common/=alpha
        support.append(dict(**meta,reference_q05=whole.reference_record_q05,reference_q95=whole.reference_record_q95,**{'reference_'+b:bn[i] for i,b in enumerate(BANDS)},**{'target_'+b:bi[i] for i,b in enumerate(BANDS)},common_band_mass=alpha))
        for ti,t in enumerate(TRAITS):
            for cat in LEVELS:
                z=(labels[:,ti]==cat).astype(float);pn,pi=float(z@p),float(z@q)
                for j,band in enumerate(BANDS):
                    a=np.zeros((27,3));a[:,j]=z
                    n=fn(a);i=fi(a)
                    n=np.asarray(n)/bn[j] if bn[j]>EPS else [np.nan,np.nan];i=np.asarray(i)/bi[j] if bi[j]>EPS else [np.nan,np.nan]
                    rows.append(dict(**meta,trait=t,category=cat,climate_band=band,reference_lower=n[0],reference_upper=n[1],target_lower=i[0],target_upper=i[1],delta_lower=i[0]-n[1],delta_upper=i[1]-n[0]))
                # Because column masses are fixed, weighted conditional frequency is linear in joint masses.
                wn=np.divide(common,bn,out=np.zeros(3),where=bn>EPS);wi=np.divide(common,bi,out=np.zeros(3),where=bi>EPS)
                cn=fn(z[:,None]*wn);ci=fi(z[:,None]*wi)
                # Transport native within-band composition to target climate proportions; zero native bands unrepresented.
                w=np.divide(bi,bn,out=np.zeros(3),where=bn>EPS);missing=float(bi[bn<=EPS].sum());tlo,thi=fn(z[:,None]*w);thi+=missing
                full.append(dict(**meta,trait=t,category=cat,reference_frequency=pn,target_frequency=pi,raw_delta=pi-pn,standardized_reference_lower=cn[0],standardized_reference_upper=cn[1],standardized_target_lower=ci[0],standardized_target_upper=ci[1],standardized_delta_lower=ci[0]-cn[1],standardized_delta_upper=ci[1]-cn[0],transport_lower=tlo,transport_upper=thi,transport_residual_lower=pi-thi,transport_residual_upper=pi-tlo,missing_native_band_mass=missing))
    a=pd.DataFrame(rows);b=pd.DataFrame(full);c=pd.DataFrame(support)
    assert (len(a),len(b),len(c))==(1728,576,64)
    assert not a.duplicated(KEY+['trait','category','climate_band']).any() and not b.duplicated(KEY+['trait','category']).any()
    # A sign is resolved only outside a numerical tolerance.
    for d,pre in [(a,'delta'),(b,'standardized_delta'),(b,'transport_residual')]:
        d[pre+'_sign']=np.select([d[pre+'_lower']>1e-7,d[pre+'_upper']<-1e-7],['positive','negative'],default='unresolved')
    out.mkdir(parents=True,exist_ok=True)
    for name,d in [('band_frequency_bounds',a),('standardized_transport_bounds',b),('support',c)]:d.to_csv(out/(name+'.csv'),index=False)
    print('PASS',len(a),len(b),len(c))
    keep=(b.comparison=='introduced_vs_native')&(b.adjustment=='common_availability')&(b.variable=='chelsa_bio15')
    print(b[keep][['species','background','weight','trait','category','raw_delta','standardized_delta_lower','standardized_delta_upper','transport_residual_lower','transport_residual_upper']].to_string(index=False))
    print('BAND SIGNS',a[(a.comparison=='introduced_vs_native')&(a.adjustment=='common_availability')&(a.variable=='chelsa_bio15')].groupby(['species','trait','climate_band','delta_sign']).size())
    (out/'receipt.json').write_text(json.dumps(dict(status='COMPLETE',source=161089,source_sha256=SHA,band_rows=len(a),standardized_rows=len(b),support_rows=len(c),constraints='CDF order, quantiles, exact archived strict tails, Cantelli, signed-square Markov, exact state/band margins',relaxation=True,no_raw_fit=True,no_causal_inference=True),indent=2)+'\n')

def test():
    x=np.array([-2.,0.,0.,1.,4.]);w=np.array([.1,.2,.2,.3,.2]);mu=w@x;v=w@((x-mu)**2);anchor=0.;sl=w@np.minimum(x,0)**2;sh=w@np.maximum(x,0)**2
    st=[(-2.,False,0.,.05),(-2.,True,.05,1.),(0.,False,0.,.5),(0.,True,.5,1.),(4.,False,0.,.95),(4.,True,.95,1.)]
    for cut in [-3.,-2.,0.,.5,1.,4.,5.]:
        for closed in [False,True]:
            a,b=cdf_bound(cut,closed,st,mu,v,anchor,sl,sh);p=w@(x<=cut if closed else x<cut);assert a-EPS<=p<=b+EPS,(a,p,b)
    print('PASS discrete ties and empty bands')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();test();run(a.source,a.out)
