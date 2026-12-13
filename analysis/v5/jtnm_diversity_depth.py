"""Fixed-depth record rarefaction of existing JTNM climate cells. No identifiers."""
import hashlib,json,sys,zipfile
from pathlib import Path
import numpy as np
from scipy.stats import hypergeom
try:
    from . import jtnm_trait_diversity as V
except ImportError:
    import jtnm_trait_diversity as V

DEPTHS=(20,50,100)
DRAWS=256
TRAITS=('joint','chroma','angle','outline')
TOL=1e-8

def project(p):
    q=p.reshape(*p.shape[:-1],3,3,3)
    return [p,q.sum((-2,-1)),q.sum((-3,-1)),q.sum((-3,-2))]

def expected_entropy(counts,depth):
    """Exact finite-roster expectation of plug-in entropy, without replacement."""
    counts=np.asarray(counts,int);N=int(counts.sum());assert N>=depth
    k=np.arange(1,depth+1);p=k/depth
    return float(np.sum(hypergeom.pmf(k[None,:],N,counts[:,None],depth)*(-p*np.log(p))[None,:]))

def metrics_counts(counts,w,depth):
    counts=np.asarray(counts,int);w=np.asarray(w,float);n=counts.sum(1)
    assert counts.shape==(len(w),27) and (counts>=0).all() and (n>=depth).all()
    V.close(w.sum(),1.);assert (w>0).all()
    probs=counts/n[:,None];old=V.decomp(probs,w)
    # One common random sample per context for all modules. Stream across cells.
    rng=np.random.default_rng(int.from_bytes(hashlib.sha256(counts.astype('<i8').tobytes()+str(depth).encode()).digest()[:8],'big'))
    pool=np.zeros((DRAWS,27));sample_alpha=np.zeros((DRAWS,4));exact_alpha=np.zeros(4)
    for c,weight in zip(counts,w):
        d=rng.multivariate_hypergeometric(c,depth,size=DRAWS)/depth
        pool+=weight*d
        for j,(cp,dp) in enumerate(zip(project(c),project(d))):
            exact_alpha[j]+=weight*expected_entropy(cp,depth)
            sample_alpha[:,j]+=weight*V.entropy(dp)
    result={}
    for j,(trait,cp,pp,pooled) in enumerate(zip(TRAITS,project(counts),project(probs),project(pool))):
        h_beta=V.entropy(pooled)-sample_alpha[:,j]
        assert h_beta.min()>=-TOL
        # Control variate: exact E[H_alpha] plus MC E[H_beta].
        ha=float(exact_alpha[j]);hb=float(h_beta.mean());hg=ha+hb
        cc=np.sum(pp*pp,axis=1)
        cd=cc+(1-cc)*(n-depth)/(depth*(n-1))
        c_alpha=float(w@cd);c_gamma=float((w@pp)@(w@pp)+np.sum(w*w*(cd-cc)))
        assert 0<c_gamma<=c_alpha+TOL
        # Distinct-record collision probabilities: no self-pairs within cell.
        distinct=np.sum(cp*(cp-1),axis=1)/(n*(n-1))
        da=float(w@distinct);dg=float((w@pp)@(w@pp)+np.sum(w*w*(distinct-cc)))
        result[trait]=dict(H_alpha=ha,H_beta=hb,H_gamma=hg,D1_alpha=float(np.exp(ha)),D1_beta=float(np.exp(hb)),D1_gamma=float(np.exp(hg)),D2_alpha=1/c_alpha,D2_beta=c_alpha/c_gamma,D2_gamma=1/c_gamma,
            beta_MC_SE=float(h_beta.std(ddof=1)/np.sqrt(DRAWS)),alpha_MC_check=float(sample_alpha[:,j].mean()-ha),alpha_MC_SE=float(sample_alpha[:,j].std(ddof=1)/np.sqrt(DRAWS)),distinct_alpha_collision=da,distinct_gamma_collision=dg,distinct_beta_concentration_difference=da-dg)
    result['total_correlation']={k:sum(result[t][k] for t in TRAITS[1:])-result['joint'][k] for k in ('H_alpha','H_beta','H_gamma')}
    return old,result

def summarize(a,b,m,depth_gate=None):
    if depth_gate is None:depth_gate=np.minimum(a['n'],b['n'])
    assert len(depth_gate)==len(m)
    out={}
    for depth in DEPTHS:
        md=m*(depth_gate>=depth);mass=float(md.sum());keep=md>0
        row=dict(status='descriptive' if mass>0 else 'no_depth_support',common_mass=mass,prior_fraction=mass/float(m.sum()),contexts=int(keep.sum()))
        if mass:
            w=md[keep]/mass
            for tag,p in [('reference',a),('target',b)]:
                count=p['state_counts'][keep];assert (count.sum(1)==p['n'][keep]).all()
                old,new=metrics_counts(count,w,depth)
                weighted=p['joint'][keep]/p['p'][keep,None]
                row[tag]=dict(weighted=V.decomp(weighted,w),unweighted=old,rarefied=new)
            row['delta']={mode:{t:{k:row['target'][mode][t][k]-v for k,v in row['reference'][mode][t].items() if k.startswith(('H_','D1_','D2_')) or k.startswith('distinct_')} for t in (*TRAITS,'total_correlation')} for mode in ('weighted','unweighted','rarefied')}
        out[str(depth)]=row
    return out

def verify_receipts(old, new, old_bytes, new_bytes):
    """Authenticate each run's own receipt; only numerical replay error values may drift."""
    a=json.loads(old_bytes);b=json.loads(new_bytes)
    assert old['original_receipt_sha256']==hashlib.sha256(old_bytes).hexdigest(), 'prior receipt hash'
    assert new['original_receipt_sha256']==hashlib.sha256(new_bytes).hexdigest(), 'new receipt hash'
    assert a.keys()==b.keys(), 'receipt schema mismatch'
    x=a.pop('PR258_replay_errors');y=b.pop('PR258_replay_errors')
    assert a==b, 'receipt invariant mismatch'
    assert x.keys()==y.keys(), 'replay error roster mismatch'
    for key in x:
        assert np.isfinite([x[key],y[key]]).all() and min(x[key],y[key])>=0 and max(x[key],y[key])<=TOL, 'replay error bound: '+key
        V.close(x[key],y[key])
    # This provenance link is to the respective run, not an invariant numerical output.
    old.pop('original_receipt_sha256');new.pop('original_receipt_sha256')


def verify(prior,new):
    p=Path(prior);assert hashlib.sha256(p.read_bytes()).hexdigest()=='e7b536d43f0a908f09b3236419034b04f9ef6a2ad9ce2d052b46dabfbd971bec'
    with zipfile.ZipFile(p) as z:
        assert z.testzip() is None
        old=json.loads(z.read('jtnm_direct.json'));old_receipt=z.read('receipt.json')
    d=json.loads(Path(new).read_text());n=0
    verify_receipts(old,d,old_receipt,Path(new).with_name('receipt.json').read_bytes())
    def cmp(a,b,path='root'):
        nonlocal n
        if isinstance(a,dict):
            assert isinstance(b,dict) and a.keys()==b.keys(), 'schema: '+path
            for k in a:cmp(a[k],b[k],path+'.'+k)
        elif isinstance(a,list):
            assert isinstance(b,list) and len(a)==len(b), 'length: '+path
            for i,(v,w) in enumerate(zip(a,b)):cmp(v,w,path+'['+str(i)+']')
        elif isinstance(a,float):
            np.testing.assert_allclose(a,b,rtol=0,atol=TOL,err_msg=path);n+=1
        elif isinstance(a,int) and not isinstance(a,bool):
            assert type(a)==type(b) and a==b, 'integer: '+path;n+=1
        else:assert type(a)==type(b) and a==b, 'invariant: '+path
    for c in d['results']:
        common=[]
        for r in c['summaries']:
            if r['status']!='descriptive':continue
            q=r.pop('depth_diversity');assert set(q)==set(map(str,DEPTHS))
            masses=[]
            for depth in DEPTHS:
                v=q[str(depth)];mass=v['common_mass'];masses.append(mass)
                assert 0<=mass<=r['common_mass']+TOL
                if mass==0:assert v['status']=='no_depth_support';continue
                for mode in ('weighted','unweighted','rarefied'):
                    for tag in ('reference','target'):
                        for tr in TRAITS:
                            a=v[tag][mode][tr];V.close(a['H_alpha']+a['H_beta'],a['H_gamma']);V.close(a['D1_alpha']*a['D1_beta'],a['D1_gamma']);V.close(a['D2_alpha']*a['D2_beta'],a['D2_gamma'])
                if depth==20:
                    V.close(mass,r['common_mass']);cmp(r['trait_diversity']['common']['reference'],v['reference']['weighted']);cmp(r['trait_diversity']['common']['target'],v['target']['weighted'])
            assert all(x>=y-TOL for x,y in zip(masses,masses[1:]))
            if r['support']=='four_way':common.append(masses)
        for a in common[1:]:V.close(a,common[0])
    cmp(old,d);print('PASS PR327 legacy and equal-depth aggregate replay',n)

def self_test():
    import itertools
    c=np.array([3,2,2]);arr=np.repeat(np.arange(3),c);exact=np.mean([V.entropy(np.bincount(arr[list(ix)],minlength=3)/3) for ix in itertools.combinations(range(7),3)])
    V.close(expected_entropy(c,3),exact)
    rng=np.random.default_rng(328);c=rng.multinomial(120,np.ones(27)/27,size=5);w=np.ones(5)/5
    a,b=metrics_counts(c,w,120)
    for t in TRAITS:
        for k in ('H_alpha','H_beta','H_gamma','D2_alpha','D2_beta','D2_gamma'):V.close(a[t][k],b[t][k])
    for d in DEPTHS:
        a,b=metrics_counts(c,w,d)
        for t in TRAITS:
            v=b[t];V.close(v['H_alpha']+v['H_beta'],v['H_gamma']);V.close(v['D2_alpha']*v['D2_beta'],v['D2_gamma']);assert abs(v['alpha_MC_check'])<=6*v['alpha_MC_SE']+TOL
    # Regression test: different authentic receipts from tiny floating-point
    # replay differences are permitted, but changed source, roster, tolerance,
    # receipt hash, or schema is rejected.
    def receipt_fixture(r):
        raw=json.dumps(r).encode();return {'original_receipt_sha256':hashlib.sha256(raw).hexdigest()},raw
    r={'source':161089,'rows':{'support':480},'PR258_SHA256':'pinned', 'PR258_replay_errors':{'reference':3e-16}}
    a,ra=receipt_fixture(r);s=dict(r,PR258_replay_errors={'reference':4e-16});b,rb=receipt_fixture(s)
    assert a!=b;verify_receipts(a,b,ra,rb);assert a==b=={}
    cases=[dict(s,source=1),dict(s,rows={'support':479}),dict(s,PR258_SHA256='other'),dict(s,PR258_replay_errors={'reference':2*TOL}),dict(s,PR258_replay_errors={'other':3e-16}),dict(s,unexpected=True)]
    for case in cases:
        a,ra=receipt_fixture(r);b,rb=receipt_fixture(case)
        try:verify_receipts(a,b,ra,rb)
        except AssertionError:pass
        else:raise AssertionError('invalid receipt accepted')
    a,ra=receipt_fixture(r);b,rb=receipt_fixture(s);b['original_receipt_sha256']='bad'
    try:verify_receipts(a,b,ra,rb)
    except AssertionError:pass
    else:raise AssertionError('bad receipt hash accepted')
    print('PASS exhaustive entropy, matched-depth diversity and authenticated receipt regression')

if __name__=='__main__':
    if len(sys.argv)==1:self_test()
    else:verify(sys.argv[1],sys.argv[2])
