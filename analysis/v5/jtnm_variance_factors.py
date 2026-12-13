"""Fixed-support variance accounting of CV native/NA climate-bin broadening.
No source acquisition. Only integrated, nonspatial aggregates are exported.
"""
import hashlib,json,math,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
try:
    from .jtnm_runner_integration import Session as Base
    from . import jtnm_cell_moments as M
except ImportError:
    from jtnm_runner_integration import Session as Base
    import jtnm_cell_moments as M

FACTORS=('geo5','month','soil_habitat','original5_quintile')
SINGLES=FACTORS+('geo1',)
MIN_N,MIN_O=10,5
TOL=1e-8

def close(a,b):
    np.testing.assert_allclose(a,b,rtol=0,atol=TOL)

def contexts(frames,arms):
    x=np.asarray(arms[0]['all_x'],float)
    cuts=np.quantile(x,[.2,.4,.6,.8],axis=0)
    out=[]
    for f,a in zip(frames,arms):
        lat=f.latitude.to_numpy(float);lon=f.longitude.to_numpy(float)
        assert np.isfinite(lat+lon).all() and (abs(lat)<=90).all() and (abs(lon)<=180).all()
        z={}
        for d in (5,1):
            z['geo'+str(d)]=np.minimum(np.floor((lat+90)/d).astype(int),180//d-1)*(360//d)+np.floor(((lon+180)%360)/d).astype(int)
        month=pd.to_datetime(f.observed_on,format='mixed',errors='coerce',utc=True).dt.month.to_numpy(float)
        z['month']=np.where(np.isfinite(month),month,-1).astype(int)
        z['soil_habitat']=np.array([str(s)+'|'+str(h) for s,h in zip(f.soil_class,f.habitat_3x3)],str)
        xx=np.asarray(a['all_x'],float);assert xx.shape==(len(f),5) and np.isfinite(xx).all()
        z['original5_quintile']=np.ravel_multi_index(tuple(np.searchsorted(cuts[:,j],xx[:,j],side='right') for j in range(5)),(5,)*5)
        out.append(z)
    # Shared numerical codes; unknown values form distinct groups in the exact
    # partition but are not eligible for strict environmental matching.
    result=[{},{}]
    for name in SINGLES:
        vals=[z[name].astype(str) for z in out]
        keys,inv=np.unique(np.concatenate(vals),return_inverse=True)
        known=np.array([s!='-1' and 'UNKNOWN' not in s and 'nan' not in s.lower() for s in keys])
        for i,v in enumerate(np.split(inv,[len(vals[0])])):result[i][name]=(v,known[v])
    return result

def slice_arm(a,keep):
    return tuple(v[keep] for v in a)

def profile(a,k):
    c,w,y,u,f=a[:5];return M.profile(c,w,y,np.zeros_like(y,dtype=int),u,k)

def group_stats(a,columns,k,levels=None):
    c,w,y,u,f=a[:5];w=np.asarray(w,float);ok=w>0
    c=c[ok];w=w[ok]/w[ok].sum();y=y[ok];u=u[ok]
    key=np.column_stack([c]+[v[ok] for v in columns]).astype(int)
    if levels is None:levels,idx=np.unique(key,axis=0,return_inverse=True)
    else:
        lookup={tuple(r):i for i,r in enumerate(levels)}
        idx=np.array([lookup[tuple(r)] for r in key],int)
    idx=idx.reshape(-1);n=len(levels)
    p=np.bincount(idx,w,minlength=n);count=np.bincount(idx,minlength=n)
    _,ui=np.unique(u,return_inverse=True)
    pairs=np.unique(np.column_stack([idx,ui]),axis=0)
    obs=np.bincount(pairs[:,0],minlength=n)
    sums=np.column_stack([np.bincount(idx,w*y[:,j],minlength=n) for j in range(3)])
    mu=np.divide(sums,p[:,None],out=np.zeros_like(sums),where=p[:,None]>0)
    v=np.column_stack([np.bincount(idx,w*(y[:,j]-mu[idx,j])**2,minlength=n) for j in range(3)])
    var=np.divide(v,p[:,None],out=np.zeros_like(v),where=p[:,None]>0)
    return dict(keys=levels,p=p,n=count,o=obs,mu=mu,var=var)

def weights_in_parent(p,parent,m):
    pm=np.bincount(parent,p,minlength=len(m));assert (pm[m>0]>0).all()
    return np.divide(p*m[parent],pm[parent],out=np.zeros_like(p),where=pm[parent]>0)/m.sum()

def exact(a,m,columns,k):
    s=group_stats(a,columns,k);w=weights_in_parent(s['p'],s['keys'][:,0],m)
    close(w.sum(),1)
    return (w@s['var'],float(w[(s['n']<MIN_N)|(s['o']<MIN_O)].sum()),float(w[s['o']==1].sum()),int((w>0).sum()))

def parent_between(mu,parent,w,k):
    mass=np.bincount(parent,w,minlength=k)
    sx=np.column_stack([np.bincount(parent,w*mu[:,j],minlength=k) for j in range(3)])
    mean=np.divide(sx,mass[:,None],out=np.zeros_like(sx),where=mass[:,None]>0)
    return mu-mean[parent]

def repeated(arms,parts,m,name):
    # Environmental factors share actual categories between both ranges;
    # geographical groups are only repeated within each range.
    k=len(m);ps=[];is_geo=name.startswith('geo')
    for i,a in enumerate(arms):
        c,_,_,_,fold=a[:5];v,known=parts[i][name]
        # Unknown groups remain in the full denominator but fail eligibility.
        v=np.where(known,v,-1)
        keys=np.unique(np.column_stack([c,v]),axis=0)
        h=[]
        for j in (0,1):
            take=fold==j;h.append(group_stats(slice_arm(a,take),[v[take]],k,keys))
        ps.append(h)
    def common(h):
        keep=(h[0]['keys'][:,1]>=0)&(m[h[0]['keys'][:,0]]>0)
        for s in h:keep&=(s['n']>=MIN_N)&(s['o']>=MIN_O)&(s['p']>0)
        return np.minimum(h[0]['p'],h[1]['p'])*keep
    if is_geo:
        child=[common(h) for h in ps]
        parent=[np.bincount(h[0]['keys'][:,0],p,minlength=k) for p,h in zip(child,ps)]
        cm=np.minimum(*parent)
        if cm.sum()<=0:return dict(status='no_repeat_support',common_mass=0.,support_fraction=0.)
        w=[weights_in_parent(p,h[0]['keys'][:,0],cm) for p,h in zip(child,ps)]
    else:
        keys=np.unique(np.concatenate([h[0]['keys'] for h in ps]),axis=0)
        ps=[]
        for i,a in enumerate(arms):
            v,known=parts[i][name];v=np.where(known,v,-1);fold=a[4];h=[]
            for j in (0,1):
                take=fold==j;h.append(group_stats(slice_arm(a,take),[v[take]],k,keys))
            ps.append(h)
        child=np.minimum(common(ps[0]),common(ps[1]));cm=np.bincount(keys[:,0],child,minlength=k)
        if cm.sum()<=0:return dict(status='no_repeat_support',common_mass=0.,support_fraction=0.)
        w=[child/child.sum()]*2
    assert (cm<=m+TOL).all()
    row=dict(status='descriptive',common_mass=float(cm.sum()),support_fraction=float(cm.sum()/m.sum()),parents=int((cm>0).sum()))
    for tag,h,ww in zip(('reference','target'),ps,w):
        close(ww.sum(),1)
        d=[parent_between(s['mu'],s['keys'][:,0],ww,k) for s in h]
        within=.5*ww@(h[0]['var']+h[1]['var'])
        between=.5*ww@(d[0]**2+d[1]**2);cross=ww@(d[0]*d[1]);disagreement=.5*ww@((d[0]-d[1])**2)
        close(between-cross,disagreement)
        for n,v in [('within',within),('between_plugin',between),('between_cross',cross),('panel_disagreement',disagreement),('total',within+between)]:row[tag+'_'+n]=v.tolist()
        row[tag+'_groups']=int((ww>0).sum())
    for n in ('within','between_plugin','between_cross','panel_disagreement','total'):row['delta_'+n]=(np.array(row['target_'+n])-row['reference_'+n]).tolist()
    close(row['delta_total'],np.array(row['delta_within'])+row['delta_between_plugin'])
    return row

def decompose(arms,parts,k,legacy):
    # arms: c,w,three native-scaled traits,observer string,observer fold.
    full=[profile(a,k) for a in arms];panels=[[slice_arm(a,a[4]==h) for a in arms] for h in (0,1)]
    m=M.common([profile(a,k) for pair in panels for a in pair]);assert m is not None and m.sum()>0
    out=[]
    for tag,aa,pp in [('all',arms,parts)]+[(str(h),panels[h],[{n:(v[a[4]==h],b[a[4]==h]) for n,(v,b) in p.items()} for a,p in zip(arms,parts)]) for h in (0,1)]:
        old=next(s for s in legacy if s['support']=='four_way' and s['observer_panel']==tag)
        close(m.sum(),old['common_mass']);r=[]
        for mask in list(range(16))+[16]:
            names=[FACTORS[i] for i in range(4) if mask&(1<<i)] if mask<16 else ['geo1']
            d=dict(mask=mask,factors=names)
            for a,p,arm in zip(aa,pp,('reference','target')):
                val,weak,single,n=exact(a,m,[p[g][0] for g in names],k)
                d.update({arm+'_within':val.tolist(),arm+'_weak_mass':weak,arm+'_single_observer_mass':single,arm+'_groups':n})
            d['delta_within']=(np.array(d['target_within'])-d['reference_within']).tolist();r.append(d)
        for arm in ('reference','target'):
            close(r[0][arm+'_within'],np.diag(old[arm+'_within']))
            for mask in range(16):
                for j in range(4):assert (np.array(r[mask|1<<j][arm+'_within'])<=np.array(r[mask][arm+'_within'])+TOL).all()
        shap={}
        for arm in ('reference','target'):
            v=np.array([d[arm+'_within'] for d in r[:16]]);phi=[]
            for j in range(4):
                val=np.zeros(3)
                for mask in range(16):
                    if mask&(1<<j):continue
                    size=mask.bit_count();val+=math.factorial(size)*math.factorial(3-size)/math.factorial(4)*(v[mask]-v[mask|1<<j])
                phi.append(val)
            close(np.sum(phi,axis=0),v[0]-v[15]);shap[arm]=np.array(phi)
        out.append(dict(observer_panel=tag,common_mass=float(m.sum()),partitions=r,shapley_reference=shap['reference'].tolist(),shapley_target=shap['target'].tolist(),shapley_delta=(shap['target']-shap['reference']).tolist()))
    return dict(exact=out,repeated={n:repeated(arms,parts,m,n) for n in SINGLES})

class Session(Base):
    def __init__(self,kind,folder):
        super().__init__(kind,folder);assert kind=='pr310';self.factor_rows={}
    def add310(self,meta,pc,weights,y,lab,uid,fold,component,years,cut,parts):
        super().add310(meta,pc,weights,y,lab,uid,fold,component,years,cut)
        key=self.key(meta);expected=self.expected[key];masks=[]
        for c,yr,w,label in zip(component,years,weights,('N001','I001')):
            date=np.ones(len(c),bool) if meta['panel']=='all_years' else (yr>=2018)&(yr<=2021) if meta['panel']=='2018_2021' else (yr>=2022)&(yr<=2025)
            masks.append((c==label)&date&(w>0))
        keys=np.array(expected['bins']);aa=[];pp=[]
        for i,m in enumerate(masks):
            aa.append((np.searchsorted(keys,np.asarray(pc[i],str)[m]),weights[i][m],y[i][m],np.asarray(uid[i],str)[m],fold[i][m]))
            pp.append({n:(v[m],known[m]) for n,(v,known) in parts[i].items()})
        self.factor_rows[key]=dict(case=self.result[key]['case'],**decompose(aa,pp,len(keys),self.result[key]['summaries']))
    def finish(self,out):
        super().finish(out);assert set(self.factor_rows)==set(self.result) and len(self.factor_rows)==24
        p=Path(out)/'jtnm_variance_factors.json'
        with p.open('x') as f:json.dump(dict(status='COMPLETE_VARIANCE_FACTORS',source=161089,aggregate_only=True,factors=FACTORS,repeat_min_records=MIN_N,repeat_min_observers=MIN_O,results=[self.factor_rows[k] for k in sorted(self.factor_rows)]),f,sort_keys=True,allow_nan=False)

def verify(old_zip,new_dir):
    new_dir=Path(new_dir)
    assert hashlib.sha256(Path(old_zip).read_bytes()).hexdigest()=='04c147ddc08164693eed70071fc1f4e7fd6fb73461a475838057d994c8f3facc'
    with zipfile.ZipFile(old_zip) as z:
        assert z.testzip() is None;a=json.loads(z.read('jtnm_direct.json'))
    b=json.loads((new_dir/'jtnm_direct.json').read_text())
    def cmp(x,y):
        if isinstance(x,dict):
            assert x.keys()==y.keys()
            for k in x:cmp(x[k],y[k])
        elif isinstance(x,list):
            assert len(x)==len(y)
            for u,v in zip(x,y):cmp(u,v)
        elif isinstance(x,(float,int)) and not isinstance(x,bool):close(x,y)
        else:assert x==y
    cmp({k:v for k,v in a.items() if k!='original_receipt_sha256'},{k:v for k,v in b.items() if k!='original_receipt_sha256'})
    d=json.loads((new_dir/'jtnm_variance_factors.json').read_text());assert d['status']=='COMPLETE_VARIANCE_FACTORS' and len(d['results'])==24
    assert [z['case'] for z in d['results']]==[z['case'] for z in b['results']]
    forbidden={'cell','bin','bins','latitude','longitude','obs_id','user_id','keys','observer_id'}
    def gate(x):
        if isinstance(x,dict):
            assert not forbidden&x.keys()
            for v in x.values():gate(v)
        elif isinstance(x,list):
            for v in x:gate(v)
    gate(d)
    for r in d['results']:
        assert len(r['exact'])==3 and set(r['repeated'])==set(SINGLES)
        assert all(len(a['partitions'])==17 for a in r['exact'])
    print('PASS exact previous 96 direct summaries; 72 partition panels and 120 repeat-support diagnostics')

if __name__=='__main__':verify(sys.argv[1],sys.argv[2])
