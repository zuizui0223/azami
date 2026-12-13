"""Aggregate-only alpha/beta/gamma from the exact JTNM climate mass."""
import numpy as np
import json,hashlib,sys,zipfile
from pathlib import Path
TOL=1e-8
# The JTNM handoff, unlike PR326, uses chroma/angle/outline.
TRAITS=('chroma','angle','outline')

def close(a,b):np.testing.assert_allclose(a,b,rtol=0,atol=TOL)
def entropy(p):
    p=np.asarray(p,float)
    assert np.isfinite(p).all() and (p>=0).all()
    return -(p*np.log(np.where(p>0,p,1.))).sum(-1)

def metrics(p,w):
    p=np.asarray(p,float);w=np.asarray(w,float)
    assert p.ndim==2 and w.shape==(len(p),) and (w>0).all()
    close(p.sum(1),1.);close(w.sum(),1.)
    f=w@p;ha=float(w@entropy(p));hg=float(entropy(f));hb=hg-ha
    den=np.broadcast_to(f,p.shape);ok=p>0;z=np.zeros_like(p)
    z[ok]=np.log(p[ok]/den[ok]);close(hb,(w[:,None]*p*z).sum())
    a,b,g=np.exp([ha,hb,hg]);close(a*b,g)
    a2=1/(w@(p*p).sum(1));g2=1/(f@f);b2=g2/a2
    assert hb>=-TOL and a2<=a+TOL and g2<=g+TOL and b2>=1-TOL
    return dict(H_alpha=ha,H_beta=hb,H_gamma=hg,D1_alpha=float(a),D1_beta=float(b),D1_gamma=float(g),
                D2_alpha=float(a2),D2_beta=float(b2),D2_gamma=float(g2),richness=int((f>0).sum()))

def decomp(p,w):
    out={'joint':metrics(p,w)};q=p.reshape(-1,3,3,3)
    for i,t in enumerate(TRAITS):out[t]=metrics(q.sum(tuple(j+1 for j in range(3) if j!=i)),w)
    out['total_correlation']={k:sum(out[t][k] for t in TRAITS)-out['joint'][k] for k in ('H_alpha','H_beta','H_gamma')}
    tc=out['total_correlation'];close(tc['H_gamma'],tc['H_alpha']+tc['H_beta'])
    assert tc['H_alpha']>=-TOL and tc['H_gamma']>=-TOL
    return out

def summarize(a,b,m,x,z):
    # x,z are the unmodified M.fields outputs on the exact support m.
    keep=m>0;w=m[keep]/m.sum();p,q=x['h'],z['h']
    close(w@p,x['f']);close(w@q,z['f'])
    arms=[decomp(p,w),decomp(q,w)]
    common=dict(reference=arms[0],target=arms[1])
    common['delta']={t:{k:arms[1][t][k]-v for k,v in arms[0][t].items()} for t in arms[0]}
    wa=a['p'][keep]/a['p'][keep].sum();wb=b['p'][keep]/b['p'][keep].sum()
    # Both own occupancy distributions restricted to exactly the retained cells.
    own={tag:decomp(h,v) for tag,h,v in [('NN',p,wa),('NI',p,wb),('IN',q,wa),('II',q,wb)]}
    effects={}
    for t in own['NN']:
        effects[t]={}
        for k in ('H_alpha','H_beta','H_gamma'):
            nn,ni,inn,ii=[own[tag][t][k] for tag in ('NN','NI','IN','II')]
            e=((ni-nn)+(ii-inn))/2;r=((inn-nn)+(ii-ni))/2;close(e+r,ii-nn)
            effects[t][k]=dict(environment=e,response=r,total=ii-nn,native_environment_switch=ni-nn,residual=ii-ni)
        for k in ('environment','response','total','native_environment_switch','residual'):
            close(effects[t]['H_gamma'][k],effects[t]['H_alpha'][k]+effects[t]['H_beta'][k])
    return dict(common=common,own_restricted=own,own_attribution=effects)

def verify(prior,new):
    prior=Path(prior);assert hashlib.sha256(prior.read_bytes()).hexdigest()=='bf8be97e227493040eedbefc13345b5fc5976fd87a2d7c1aa1fa8ff2b6a10346'
    with zipfile.ZipFile(prior) as f:
        assert f.testzip() is None;old=json.loads(f.read('jtnm_direct.json'))
    d=json.loads(Path(new).read_text());n=0
    def cmp(a,b):
        nonlocal n
        if isinstance(a,dict):assert a.keys()==b.keys();[cmp(v,b[k]) for k,v in a.items()]
        elif isinstance(a,list):assert len(a)==len(b);[cmp(v,u) for v,u in zip(a,b)]
        elif isinstance(a,(int,float)) and not isinstance(a,bool):close(a,b);n+=1
        else:assert a==b
    assert len(d['results'])==192
    for c in d['results']:
        for row in c['summaries']:
            if row['status']!='descriptive':assert 'trait_diversity' not in row;continue
            t=row.pop('trait_diversity');s=t['common']
            for arm in ('reference','target'):
                f=np.array(row[arm+'_f']);close(s[arm]['joint']['H_gamma'],entropy(f));close(s[arm]['joint']['D2_gamma'],1/(f@f))
                for key in ('joint',*TRAITS):
                    v=s[arm][key];close(v['H_alpha']+v['H_beta'],v['H_gamma']);close(v['D1_alpha']*v['D1_beta'],v['D1_gamma']);close(v['D2_alpha']*v['D2_beta'],v['D2_gamma'])
            for key in ('joint',*TRAITS,'total_correlation'):
                for k,v in s['delta'][key].items():close(v,s['target'][key][k]-s['reference'][key][k])
            for key in t['own_attribution']:
                for k,v in t['own_attribution'][key].items():
                    a,b,c,e=[t['own_restricted'][tag][key][k] for tag in ('NN','NI','IN','II')]
                    close(v['total'],e-a);close(v['environment']+v['response'],e-a);close(v['native_environment_switch'],b-a);close(v['residual'],e-b)
    # Source receipt SHA may be unchanged in a replay, but it belongs to the new
    # original runner receipt. Verify it separately in workflow inventory.
    d.pop('original_receipt_sha256');old.pop('original_receipt_sha256');cmp(old,d)
    print('PASS entire prior JTNM aggregate replay and diversity identities',n,flush=True)

def self_test():
    rng=np.random.default_rng(327)
    for _ in range(200):
        n=int(rng.integers(2,20));w=rng.dirichlet(np.ones(n));p=rng.dirichlet(np.ones(27),size=n);q=rng.dirichlet(np.ones(27),size=n)
        if _%2==0:
            p[p<.02]=0;p/=p.sum(1)[:,None]
        a,b=[dict(p=rng.dirichlet(np.ones(n))) for __ in range(2)]
        v=summarize(a,b,w,dict(h=p,f=w@p),dict(h=q,f=w@q))
        close(v['common']['reference']['joint']['H_alpha'],sum(w[i]*entropy(p[i]) for i in range(n)))
        close(v['common']['reference']['joint']['H_gamma'],entropy(w@p))
        same=summarize(a,a,w,dict(h=p,f=w@p),dict(h=p,f=w@p));close(same['common']['delta']['joint']['H_gamma'],0)
    p=np.eye(27)[:3];w=np.ones(3)/3;d=metrics(p,w);close([d['D1_alpha'],d['D1_beta'],d['D1_gamma']],[1,3,3])
    p=np.tile(np.ones(27)/27,(3,1));d=metrics(p,w);close([d['D1_alpha'],d['D1_beta'],d['D1_gamma']],[27,1,27])
    print('PASS 200 randomized entropy/MI/Hill/transport cases and limiting identities')

if __name__=='__main__':
    if len(sys.argv)==1:self_test()
    else:verify(sys.argv[1],sys.argv[2])
