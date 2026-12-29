"""Three fixed exploratory projections on the full main and GrabCut panels."""
from r2_all_cells import *
from axis_join import pair,read_axis
import sys

def designs(taxa):
    a,c,b=[],[],[]
    for t in taxa:
        x=t['x']
        distances=np.stack([cdist(x,u['x']).min(1) for u in taxa if u['sector']!=t['sector']])
        a.append((distances.min(0)<=M.THRESH).astype(float))
        c.append(np.exp(-.5*(distances/M.THRESH)**2).mean(0))
        x0=x-x.mean(0)
        b.append(np.linalg.pinv(x0) if np.linalg.cond(x0)<1e6 else np.zeros_like(x.T))
    def pool(weights):
        W=[]
        for w,t in zip(weights,taxa):
            if (w>0).sum()<2:
                W.append(np.zeros_like(t['x'].T))
                continue
            w=w/w.sum()
            W.append((t['x']-w@t['x']).T*w)
        G=sum(w@t['x'] for w,t in zip(W,taxa))
        assert np.linalg.cond(G)<1e8
        return [np.linalg.solve(G,w) for w in W]
    return {'A':pool(a),'B':b,'C':pool(c)}

def meta(T,L,theta,seed):
    # Marginal random-effects inverse variance by coefficient.
    # Include between-taxon and mapped section slope variances.
    ratios=np.exp(theta[:4])
    ratio,scale=np.exp(theta[4:6])
    weights=[]
    for i,(t,s) in enumerate(zip(T,L,strict=True)):
        if not s.any():
            weights.append(np.zeros(5))
            continue
        so=s[:,np.random.default_rng(seed+i).permutation(t['n'])]
        f=so@t['A'][:,6:11]
        r=ratios[1]+ratios[3]*(t['group'][0]=='known')
        v=np.diag(M.projected_gp(t,so,ratio,scale)+r*f@f.T)
        assert (v>0).all()
        weights.append(1/v)
    weights=np.array(weights)
    weights/=weights.sum(0)
    return [s*w[:,None] for s,w in zip(L,weights)]

def main():
    panel=sys.argv[1]
    root=Path('work/bio18_geo/private/decoded')
    out=Path('work/replay-public');out.mkdir(parents=True,exist_ok=True)
    source=root/'observations.csv.gz'
    raw,panels=prepare(source,root/'measurement_receipt.json',Path('work/final/observations-three-traits.aesgcm'),out)
    d=panels['final_full']
    if panel=='main':
        orig,_=M.load_source(source,root/'measurement_receipt.json',M.EXTRA)
        _,d,_=pair(orig,raw.loc[orig.index,'obs_id'],read_axis(root.parent/'axis'))
        assert len(d)==157493
    else:
        assert panel=='grabcut' and len(d)==158607
    mp0=pd.read_csv(M.S.MAP)
    mp=dict(zip(mp0.species,mp0.scheme+":"+mp0.section))
    c,_=M.geo_aggregate(d,1,M.EXTRA)
    z,_=M.standardise_cells(c,M.EXTRA)
    taxa=M.h.eligible_taxa(z);keys=[];counts=[]
    for t,(key,g) in zip(taxa,z.groupby('accepted_key',sort=True),strict=True):
        assert t['taxon']==str(key)
        keys.append(key);counts.append(int(g.n_photos.sum()))
        t['x']=np.column_stack([t['x'],g[['_z6','_z7']].to_numpy()])
        t['geo']=g[['latitude','longitude']].to_numpy()
    expected=(63,7112,153527) if panel=='main' else (63,7139,154462)
    assert (len(taxa),len(c),sum(counts))==expected
    lab=M.resolve(raw,keys,mp)
    plans=designs(taxa)
    print('BASE',panel,expected,'threshold',M.THRESH,'unmapped',sum(lab=='unmapped'))
    for name,ls in plans.items():
        print('SUPPORT',name,sum(int(l.any()) for l in ls),sum(int(np.any(l!=0,axis=0).sum()) for l in ls))
    rows=[];diag=[]
    for k,trait in enumerate(M.TRAITS):
        seed=20261208+10000*k
        T=M.H.prepare([dict(z=np.column_stack([t['x'],t['y'][:,k]]),geo=t['geo']) for t in taxa],lab,seed,M.H.M)
        theta,det,dg,var,scale=M.H.estimate(T,True)
        assert dg['converged'] and np.isfinite(theta).all()
        diag.append(dict(trait=trait,range_km=float(scale),boundaries=int(dg['boundaries']),start_gap=float(dg['start_objective_gap']),converged=True))
        print('DIAG',diag[-1],flush=True)
        for mode,L in plans.items():
            if mode=='B':L=meta(T,L,theta,seed)
            np.testing.assert_allclose(sum(l@t['x'] for l,t in zip(L,taxa)),np.eye(5),atol=1e-8)
            b=sum(l@t['y'] for l,t in zip(L,taxa))
            cv,_=M.projection_cov(T,L,theta,det['nugget'],seed)
            for j,axis in enumerate(M.B.AXES):
                beta=b[j,k];se=np.sqrt(cv[j,j]);delta=norm.ppf(.975)*se
                assert se>0 and np.isfinite(se)
                rows.append(dict(panel=panel,method=mode,trait=trait,axis=axis,beta=beta,se=se,lo=beta-delta,hi=beta+delta,p=2*norm.sf(abs(beta/se))))
    a=pd.DataFrame(rows)
    assert len(a)==45 and a.p.notna().all()
    a['holm15']=a.groupby('method').p.transform(lambda p:multipletests(p,method='holm')[1])
    a.to_csv(out/'abc.csv',index=False)
    (out/'diagnostics.json').write_text(json.dumps(diag))
    for line in a.to_csv(index=False).splitlines():print('ABC_RESULT',line)
if __name__=='__main__':main()
