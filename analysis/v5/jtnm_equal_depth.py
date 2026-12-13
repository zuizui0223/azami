"""CV same-support local dispersion: equal observer depth, fixed group definitions.
No source retrieval; summaries only. Observations, not identified plants.
"""
import hashlib,json,sys,zipfile
from pathlib import Path
import numpy as np
try:
    from . import jtnm_variance_factors as F
    from . import jtnm_cell_moments as M
except ImportError:
    import jtnm_variance_factors as F
    import jtnm_cell_moments as M

DEPTH=5
DRAWS=16
SPECS=('geo5','geo1','geo5_month','geo1_month')
TOL=1e-8

def close(a,b):np.testing.assert_allclose(a,b,rtol=0,atol=TOL)
def seed(*a):return int.from_bytes(hashlib.sha256('|'.join(map(str,a)).encode()).digest()[:8],'big')

def group(y,x,w,u,tag):
    """One uniformly drawn record per uniformly sampled distinct observer.
    E[sample var, ddof=1] = between-observer sample variance of means
    + average within-observer population variance. No iid observer assumption
    is needed for this finite-roster expectation.
    """
    users,inv=np.unique(u,return_inverse=True);n=len(users)
    assert n>=DEPTH and len(y)>=10
    count=np.bincount(inv,minlength=n)
    mu=np.column_stack([np.bincount(inv,y[:,j])/count for j in range(3)])
    vv=np.column_stack([np.bincount(inv,(y[:,j]-mu[inv,j])**2)/count for j in range(3)])
    xm=np.column_stack([np.bincount(inv,x[:,j])/count for j in range(5)])
    mean=mu.mean(0);within=vv.mean(0);between=mu.var(0,ddof=1)
    expect=within+between
    population=within+mu.var(0)
    close(expect-population,between/n)
    # Existing weights are only used for the same-support comparator.
    w=w/w.sum();wm=w@y;plugin=w@((y-wm)**2)
    rng=np.random.default_rng(seed('jtnm_equal_depth_v1',tag))
    order=np.argsort(inv,kind='stable');start=np.r_[0,np.cumsum(count)[:-1]]
    ids=np.array([rng.choice(n,DEPTH,replace=False) for _ in range(DRAWS)])
    assert all(len(np.unique(v))==DEPTH for v in ids)
    rec=order[start[ids]+np.floor(rng.random(ids.shape)*count[ids]).astype(int)]
    draw=y[rec].var(1,ddof=1)
    return dict(plugin=plugin,expect=expect,population=population,within_observer=within,between_observer=between,
                mean=mean,climate=xm.mean(0),draw=draw,observers=n,records=len(y))

def partition(a,parts,x,m,spec,tag):
    c,w,y,u,f=a;geo=parts[spec.split('_')[0]][0];month,known=parts['month']
    use_month=spec.endswith('_month')
    q=np.column_stack((c,month if use_month else np.zeros_like(c),geo))
    # Each panel keeps its original normalization, even for excluded groups.
    totals=[w[f==h].sum() for h in (0,1)];assert min(totals)>0
    out={}
    keys,inv=np.unique(q,axis=0,return_inverse=True);inv=inv.reshape(-1)
    order=np.argsort(inv,kind='stable');starts=np.r_[0,np.cumsum(np.bincount(inv))]
    for i,key in enumerate(keys):
        if m[key[0]]<=0:continue
        ix=order[starts[i]:starts[i+1]]
        if use_month and not known[ix].all():continue
        jj=[ix[(f[ix]==h)&(w[ix]>0)] for h in (0,1)]
        if any(len(z)<10 or len(np.unique(u[z]))<DEPTH for z in jj):continue
        mass=min(w[z].sum()/totals[h] for h,z in enumerate(jj))
        if mass<=0:continue
        out[tuple(map(int,key))]=(mass,[group(y[z],x[z],w[z],u[z],(tag,tuple(key),h)) for h,z in enumerate(jj)])
    return out

def aggregate(arms,parts,x,m,spec,tag):
    a,b=[partition(a,p,z,m,spec,(tag,i)) for i,(a,p,z) in enumerate(zip(arms,parts,x))]
    def ctx(d):
        v={}
        for key,(mass,_) in d.items():v[key[:2]]=v.get(key[:2],0)+mass
        return v
    ca,cb=ctx(a),ctx(b);shared={k:min(ca[k],cb[k]) for k in ca.keys()&cb.keys()}
    mass=sum(shared.values())
    if mass<=0:return dict(status='no_repeat_support',common_mass=0.,support_fraction=0.)
    pm=np.zeros(len(m))
    for (c,t),v in shared.items():pm[c]+=v
    assert (pm<=m+TOL).all()
    row=dict(status='descriptive',common_mass=mass,support_fraction=mass/m.sum(),contexts=len(shared),parents=int((pm>0).sum()),panels=[])
    for h in (0,1):
        p={}
        for arm,d,cc in [('reference',a,ca),('target',b,cb)]:
            z=[(key,gm/cc[key[:2]]*shared[key[:2]]/mass,gs[h]) for key,(gm,gs) in sorted(d.items()) if key[:2] in shared]
            w=np.array([v[1] for v in z]);close(w.sum(),1)
            p[arm+'_groups']=len(z);p[arm+'_min_observers']=min(v[2]['observers'] for v in z)
            for field in ('plugin','expect','population','within_observer','between_observer','mean','climate','draw'):
                p[arm+'_'+field]=np.tensordot(w,np.array([v[2][field] for v in z]),axes=1).tolist()
            close(p[arm+'_expect'],np.array(p[arm+'_within_observer'])+p[arm+'_between_observer'])
            # Same set of eligible local-month groups, same weights: exact
            # within-month population variance plus between-month mean term
            # within geographical and PC3 contexts. Distinct from unbiased draw var.
            by={}
            for key,ww,g in z:by.setdefault((key[0],key[2]),[]).append((ww,g['mean']))
            bt=np.zeros(3)
            for vs in by.values():
                ww=np.array([v[0] for v in vs]);mu=np.array([v[1] for v in vs]);bt+=ww@((mu-ww@mu/ww.sum())**2)
            p[arm+'_between_month']=bt.tolist()
            p[arm+'_local_pooled_population']=(np.array(p[arm+'_population'])+bt).tolist()
        for field in ('plugin','expect','population','within_observer','between_observer','mean','climate','draw','between_month','local_pooled_population'):
            p['delta_'+field]=(np.array(p['target_'+field])-p['reference_'+field]).tolist()
        p['observer_panel']=str(h);row['panels'].append(p)
    row['panel_mean_delta_expect']=np.mean([p['delta_expect'] for p in row['panels']],0).tolist()
    return row

class Session(F.Session):
    def __init__(self,kind,folder):super().__init__(kind,folder);self.depth_rows={}
    def add310(self,meta,pc,weights,y,lab,uid,fold,component,years,cut,parts,climate):
        super().add310(meta,pc,weights,y,lab,uid,fold,component,years,cut,parts)
        key=self.key(meta);keys=np.array(self.expected[key]['bins']);aa=[];pp=[];xx=[]
        for i,label in enumerate(('N001','I001')):
            c,yr,w=component[i],years[i],weights[i];date=np.ones(len(c),bool) if meta['panel']=='all_years' else (yr>=2018)&(yr<=2021) if meta['panel']=='2018_2021' else (yr>=2022)&(yr<=2025)
            ok=(c==label)&date&(w>0)
            aa.append((np.searchsorted(keys,np.asarray(pc[i],str)[ok]),w[ok],y[i][ok],np.asarray(uid[i],str)[ok],fold[i][ok]))
            pp.append({n:(v[ok],known[ok]) for n,(v,known) in parts[i].items()});xx.append(np.asarray(climate[i],float)[ok])
        m=M.common([F.profile(F.slice_arm(a,a[4]==h),len(keys)) for h in (0,1) for a in aa])
        assert m is not None and m.sum()>0;close(m.sum(),self.factor_rows[key]['exact'][0]['common_mass'])
        scores={s:aggregate(aa,pp,xx,m,s,key) for s in SPECS}
        # Geo-only support must reproduce PR318, same estimand before depth change.
        for s in SPECS[:2]:
            old=self.factor_rows[key]['repeated'][s];new=scores[s]
            close(new['common_mass'],old['common_mass'])
            if new['status']=='descriptive':
                for a in ('reference','target'):
                    close(np.mean([p[a+'_plugin'] for p in new['panels']],0),old[a+'_within'])
        self.depth_rows[key]=dict(case=self.result[key]['case'],scores=scores)
    def finish(self,out):
        super().finish(out);assert set(self.depth_rows)==set(self.result) and len(self.depth_rows)==24
        with (Path(out)/'jtnm_equal_depth.json').open('x') as f:json.dump(dict(status='COMPLETE_EQUAL_DEPTH',source=161089,aggregate_only=True,depth=DEPTH,draws=DRAWS,results=[self.depth_rows[k] for k in sorted(self.depth_rows)]),f,sort_keys=True,allow_nan=False)

def verify(old_zip,new_dir):
    p=Path(new_dir);assert hashlib.sha256(Path(old_zip).read_bytes()).hexdigest()=='86ce47774a47e047e98d2abbcb8e63f4ba845f17de8975db29516e55e00b054c'
    with zipfile.ZipFile(old_zip) as z:
        assert z.testzip() is None;a=json.loads(z.read('jtnm_variance_factors.json'))
    b=json.loads((p/'jtnm_variance_factors.json').read_text())
    def cmp(x,y):
        if isinstance(x,dict):assert x.keys()==y.keys();[cmp(x[k],y[k]) for k in x]
        elif isinstance(x,list):assert len(x)==len(y);[cmp(v,w) for v,w in zip(x,y)]
        elif isinstance(x,(float,int)) and not isinstance(x,bool):close(x,y)
        else:assert x==y
    cmp(a,b)
    d=json.loads((p/'jtnm_equal_depth.json').read_text());assert d['status']=='COMPLETE_EQUAL_DEPTH' and d['depth']==DEPTH and d['draws']==DRAWS and len(d['results'])==24
    assert [r['case'] for r in d['results']]==[r['case'] for r in b['results']]
    forbidden={'cell','bin','bins','latitude','longitude','obs_id','user_id','keys','observer_id'}
    def gate(v):
        if isinstance(v,dict):assert not forbidden&v.keys();[gate(x) for x in v.values()]
        elif isinstance(v,list):[gate(x) for x in v]
    gate(d)
    for r in d['results']:
        assert set(r['scores'])==set(SPECS)
        for s in r['scores'].values():
            if s['status']=='descriptive':assert len(s['panels'])==2 and 0<s['support_fraction']<=1+TOL
            else:assert s['status']=='no_repeat_support' and s['common_mass']==0
    print('PASS exact PR318 replay and 96 fixed equal-depth diagnostics')

if __name__=='__main__':verify(sys.argv[1],sys.argv[2])
