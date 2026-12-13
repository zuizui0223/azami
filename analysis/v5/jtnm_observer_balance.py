"""Outcome-blind bounded climate balance; local group masses are preserved."""
import json,hashlib,sys,zipfile
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix,eye,hstack,vstack
try:
    from . import jtnm_equal_depth as D
except ImportError:
    import jtnm_equal_depth as D

TOL=1e-8
SPECS=('geo5_month','geo1_month')
MODES=('mean','mean_square')

def roster(a,parts,x,m,spec):
    c,w,y,u,f=a; geo=parts[spec.split('_')[0]][0];month,known=parts['month']
    q=np.column_stack((c,month,geo));tot=[w[f==h].sum() for h in (0,1)]
    keys,inv=np.unique(q,axis=0,return_inverse=True);inv=inv.reshape(-1)
    order=np.argsort(inv,kind='stable');starts=np.r_[0,np.cumsum(np.bincount(inv))];out={}
    for i,key in enumerate(keys):
        if m[key[0]]<=0:continue
        ix=order[starts[i]:starts[i+1]]
        if not known[ix].all():continue
        jj=[ix[(f[ix]==h)&(w[ix]>0)] for h in (0,1)]
        if any(len(z)<10 or len(np.unique(u[z]))<D.DEPTH for z in jj):continue
        mass=min(w[z].sum()/tot[h] for h,z in enumerate(jj))
        if mass<=0:continue
        panels=[]
        for z in jj:
            _,v=np.unique(u[z],return_inverse=True);n=int(v.max())+1;counts=np.bincount(v)
            def avg(mat):return np.column_stack([np.bincount(v,mat[:,j])/counts for j in range(mat.shape[1])])
            mu=avg(y[z]);var=avg((y[z]-mu[v])**2);xm=avg(x[z])
            if not all(np.isfinite(a).all() for a in (mu,var,xm)):raise ValueError('nonfinite roster')
            panels.append((mu,var,xm))
        out[tuple(map(int,key))]=(mass,panels)
    return out

def balance(groups,mode):
    """Four ordered range/panel arms; each group=(normalized group mass,mu,var,xm).
    Optimize L1 distance to equal-observer weights; no trait enters optimizer.
    Multipliers fixed in [.5,2]; preserve group totals and equalize climate
    means (and marginal second moments of observer climate means).
    """
    masses=[];features=[];arm=[];gid=[];g=[]
    for a,gg in enumerate(groups):
        D.close(sum(z[0] for z in gg),1.)
        for mass,mu,var,x in gg:
            n=len(mu);g.append((mass,mu,var,x));masses.extend([mass/n]*n);features.append(x);arm.extend([a]*n);gid.extend([len(g)-1]*n)
    base=np.asarray(masses);x=np.concatenate(features);arm=np.asarray(arm);gid=np.asarray(gid);n=len(base)
    raw=np.column_stack((x,x*x)) if mode=='mean_square' else x
    scale=np.maximum(np.abs(raw).max(0),1.);feat=raw/scale
    # Unknown multipliers, group equality rows and 3 sets of moment contrasts.
    group_mass=np.asarray([t[0] for t in g]);rr=list(gid);cc=list(range(n));vv=list(base/group_mass[gid]);rhs=[1.]*len(g)
    for a in (1,2,3):
        ids=np.flatnonzero((arm==0)|(arm==a));sign=np.where(arm[ids]==a,1.,-1.)
        for j in range(feat.shape[1]):
            rr.extend([len(rhs)]*len(ids));cc.extend(ids.tolist());vv.extend((base[ids]*sign*feat[ids,j]).tolist());rhs.append(0.)
    A=coo_matrix((vv,(rr,cc)),shape=(len(rhs),n)).tocsr()
    # Auxiliary abs(multiplier-1). L1 objective weighted by base mass.
    I=eye(n,format='csr');U=vstack([hstack([I,-I]),hstack([-I,-I])],format='csr')
    E=hstack([A,coo_matrix((len(rhs),n))],format='csr')
    fit=linprog(np.r_[np.zeros(n),base],A_ub=U,b_ub=np.r_[np.ones(n),-np.ones(n)],A_eq=E,b_eq=rhs,bounds=[(.5,2.)]*n+[(0.,1.)]*n,method='highs',options={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10})
    if fit.status==2:return None
    if not fit.success:raise RuntimeError(f'LP status {fit.status}')
    k=fit.x[:n];D.close(A@k,rhs)
    if np.min(k)<.5-TOL or np.max(k)>2+TOL:raise ValueError('weight bound')
    # Common support and exactly the same group masses before/after.
    result=[];start=0
    for a,gg in enumerate(groups):
        res={name:np.zeros(3) for name in ('raw_within','raw_between','raw_population','balanced_within','balanced_between','balanced_population')}
        for name in ('raw_climate','balanced_climate','raw_climate_square','balanced_climate_square'):res[name]=np.zeros(5)
        res.update(l1=0.,min_relative_ess=1.)
        for mass,mu,var,x in gg:
            nn=len(mu);z=k[start:start+nn];start+=nn;D.close(z.mean(),1.)
            for name,p in [('raw',np.ones(nn)/nn),('balanced',z/z.sum())]:
                mean=p@mu;w=p@var;b=p@((mu-mean)**2)
                res[name+'_within']+=mass*w;res[name+'_between']+=mass*b;res[name+'_population']+=mass*(w+b)
                res[name+'_climate']+=mass*(p@x);res[name+'_climate_square']+=mass*(p@(x*x))
            res['l1']+=mass*np.mean(np.abs(z-1));res['min_relative_ess']=min(res['min_relative_ess'],float(z.sum()**2/(nn*(z@z))))
        result.append({k:float(v) if np.ndim(v)==0 else v.tolist() for k,v in res.items()})
    for t in result[1:]:
        D.close(t['balanced_climate'],result[0]['balanced_climate'])
        if mode=='mean_square':D.close(t['balanced_climate_square'],result[0]['balanced_climate_square'])
    return result

def aggregate(arms,parts,x,m,spec,old):
    a,b=[roster(aa,p,z,m,spec) for aa,p,z in zip(arms,parts,x)]
    def ctx(d):
        out={}
        for key,(mass,_) in d.items():out[key[:2]]=out.get(key[:2],0)+mass
        return out
    ca,cb=ctx(a),ctx(b);shared={key:min(ca[key],cb[key]) for key in sorted(ca.keys()&cb.keys())};total=sum(shared.values());D.close(total,old['common_mass'])
    # Before feasibility filtering, replay PR322 population/expected moments
    # on the entire prior support, not only on successful balance contexts.
    if total:
        assert len(shared)==old['contexts']
        for h in (0,1):
            for arm,d,cc in [('reference',a,ca),('target',b,cb)]:
                within=np.zeros(3);between=np.zeros(3);between_sample=np.zeros(3);climate=np.zeros(5)
                for key,(gm,pp) in sorted(d.items()):
                    if key[:2] not in shared:continue
                    mass=gm/cc[key[:2]]*shared[key[:2]]/total
                    mu,var,xm=pp[h];within+=mass*var.mean(0);between+=mass*mu.var(0)
                    between_sample+=mass*mu.var(0,ddof=1);climate+=mass*xm.mean(0)
                for field,val in [('population',within+between),('expect',within+between_sample),('within_observer',within),('between_observer',between_sample),('climate',climate)]:
                    D.close(val,old['panels'][h][arm+'_'+field])
    out={}
    for mode in MODES:
        pieces=[]
        for key,mass in shared.items():
            groups=[[(gm/cc[key],*pp[h]) for g,(gm,pp) in sorted(d.items()) if g[:2]==key] for d,cc in ((a,ca),(b,cb)) for h in (0,1)]
            r=balance(groups,mode)
            if r is not None:pieces.append((mass,r))
        mass=sum(p[0] for p in pieces)
        row=dict(status='descriptive' if mass>0 else 'no_balance_support',common_mass=mass,support_fraction=mass/total if total else 0.,contexts=len(pieces),prior_contexts=len(shared))
        if mass:
            panels=[]
            for h in (0,1):
                p={}
                for arm,j in [('reference',h),('target',2+h)]:
                    for k in pieces[0][1][j]:
                        vv=np.array([v[1][j][k] for v in pieces]);w=np.array([v[0]/mass for v in pieces]);val=vv.min() if k=='min_relative_ess' else np.tensordot(w,vv,axes=1)
                        p[arm+'_'+k]=val.tolist()
                for k in ('raw_within','raw_between','raw_population','balanced_within','balanced_between','balanced_population','raw_climate','balanced_climate','raw_climate_square','balanced_climate_square'):
                    p['delta_'+k]=(np.array(p['target_'+k])-p['reference_'+k]).tolist()
                p['observer_panel']=str(h);panels.append(p)
            row['panels']=panels
        out[mode]=row
    if out['mean_square']['common_mass']>out['mean']['common_mass']+TOL:raise ValueError('nested support')
    return out

class Session(D.Session):
    def __init__(self,kind,folder):super().__init__(kind,folder);self.balance_rows={}
    def add310(self,meta,pc,weights,y,lab,uid,fold,component,years,cut,parts,climate):
        super().add310(meta,pc,weights,y,lab,uid,fold,component,years,cut,parts,climate)
        key=self.key(meta);keys=np.array(self.expected[key]['bins']);aa=[];pp=[];xx=[]
        for i,label in enumerate(('N001','I001')):
            c,yr,w=component[i],years[i],weights[i];date=np.ones(len(c),bool) if meta['panel']=='all_years' else (yr>=2018)&(yr<=2021) if meta['panel']=='2018_2021' else (yr>=2022)&(yr<=2025)
            ok=(c==label)&date&(w>0)
            aa.append((np.searchsorted(keys,np.asarray(pc[i],str)[ok]),w[ok],y[i][ok],np.asarray(uid[i],str)[ok],fold[i][ok]))
            pp.append({n:(v[ok],known[ok]) for n,(v,known) in parts[i].items()});xx.append(np.asarray(climate[i],float)[ok])
        m=D.M.common([D.F.profile(D.F.slice_arm(a,a[4]==h),len(keys)) for h in (0,1) for a in aa]);assert m is not None
        old=self.depth_rows[key]['scores'];scores={s:aggregate(aa,pp,xx,m,s,old[s]) for s in SPECS}
        self.balance_rows[key]=dict(case=self.result[key]['case'],scores=scores)
    def finish(self,out):
        super().finish(out);assert set(self.balance_rows)==set(self.result) and len(self.balance_rows)==24
        with (Path(out)/'jtnm_observer_balance.json').open('x') as f:json.dump(dict(status='COMPLETE_OBSERVER_BALANCE',source=161089,aggregate_only=True,bounds=[.5,2.],results=[self.balance_rows[k] for k in sorted(self.balance_rows)]),f,sort_keys=True,allow_nan=False)

def verify(prior,out):
    p=Path(out);assert hashlib.sha256(Path(prior).read_bytes()).hexdigest()=='10a434f89818d6d79814fabe07ad68fbe392053babc984b02b065ffe8ccf7950'
    with zipfile.ZipFile(prior) as z:
        assert z.testzip() is None;a=json.loads(z.read('jtnm_equal_depth.json'))
    b=json.loads((p/'jtnm_equal_depth.json').read_text())
    def cmp(x,y):
        if isinstance(x,dict):assert x.keys()==y.keys();[cmp(x[k],y[k]) for k in x]
        elif isinstance(x,list):assert len(x)==len(y);[cmp(v,w) for v,w in zip(x,y)]
        elif isinstance(x,(float,int)) and not isinstance(x,bool):D.close(x,y)
        else:assert x==y
    cmp(a,b);d=json.loads((p/'jtnm_observer_balance.json').read_text());assert d['status']=='COMPLETE_OBSERVER_BALANCE' and len(d['results'])==24
    assert [r['case'] for r in d['results']]==[r['case'] for r in a['results']]
    forbidden={'cell','bin','bins','latitude','longitude','obs_id','user_id','keys','observer_id'}
    def gate(v):
        if isinstance(v,dict):assert not forbidden&v.keys();[gate(x) for x in v.values()]
        elif isinstance(v,list):[gate(x) for x in v]
    gate(d)
    for r,old in zip(d['results'],a['results']):
        assert set(r['scores'])==set(SPECS)
        for name,ss in r['scores'].items():
            assert set(ss)==set(MODES)
            for mode,s in ss.items():
                assert 0<=s['common_mass']<=old['scores'][name]['common_mass']+TOL
                if s['status']=='descriptive':
                    for v in s['panels']:
                        D.close(v['delta_balanced_climate'],0.)
                        if mode=='mean_square':D.close(v['delta_balanced_climate_square'],0.)
                        for arm in ('reference','target'):
                            assert .5-TOL<=v[arm+'_min_relative_ess']<=1+TOL
                            for t in ('raw','balanced'):D.close(v[arm+'_'+t+'_population'],np.array(v[arm+'_'+t+'_within'])+v[arm+'_'+t+'_between'])
                else:assert s['status']=='no_balance_support' and s['common_mass']==0
    print('PASS PR322 exact replay and 96 fixed climate balance diagnostics')

if __name__=='__main__':verify(sys.argv[1],sys.argv[2])
