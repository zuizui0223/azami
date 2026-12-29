"""Full GrabCut R2 at 1 degree. No ecological subsampling.
Cross-sector gate from the historical source. Each participating taxon has
unit total mass under the primary endpoint-balanced pair projection."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests
from r2_original_complete import M,prepare

def edges(taxa):
    h=M.h
    out=[]
    for i,t in enumerate(taxa):
        for j in range(i):
            u=taxa[j]
            if t['sector']==u['sector']:continue
            a=cdist(t['x'],u['x'])<=M.THRESH
            hits=int(a.sum())
            if hits<h.MIN_ANALOG_CELL_PAIRS or min(a.any(0).sum(),a.any(1).sum())<h.MIN_DISTINCT_CELLS_PER_SIDE:continue
            out.append((j,i,hits*h.RAREFIED_CELLS**2>=h.MIN_ANALOG_CELL_PAIRS*a.size))
    return out

def degree(taxa,pairs):
    kinds={tuple(sorted([taxa[i]['sector'],taxa[j]['sector']])) for i,j in pairs}
    assert len(kinds)>=M.h.MIN_SECTOR_PAIR_TYPES and len(pairs)>=M.h.MIN_ELIGIBLE_TAXON_PAIRS
    return np.bincount(np.array(pairs).ravel(),minlength=len(taxa)),len(kinds)

def project(taxa,pairs,equal):
    d,kinds=degree(taxa,pairs)
    weights=np.zeros(len(d))
    for i,j in pairs:
        for k in (i,j):weights[k]+=1/d[k] if equal else 1.
    np.testing.assert_allclose(weights,(d>0).astype(float) if equal else d)
    weights/=weights.sum()
    W=[(t['x']-t['x'].mean(0)).T*(w/len(t['x'])) for t,w in zip(taxa,weights)]
    A=sum(v@t['x'] for v,t in zip(W,taxa))
    assert np.linalg.cond(A)<1e8
    L=[np.linalg.solve(A,v) for v in W]
    b=sum(l@t['y'] for t,l in zip(taxa,L))
    np.testing.assert_allclose(sum(l@t['x'] for l,t in zip(L,taxa)),np.eye(5),atol=1e-10)
    def centered(field):
        return np.vstack([(t[field]-t[field].mean(0))*np.sqrt(w/len(t[field])) for t,w in zip(taxa,weights)])
    np.testing.assert_allclose(b,np.linalg.lstsq(centered('x'),centered('y'),rcond=None)[0],atol=1e-10)
    return b,L,d,kinds

def main():
    root=Path('work/bio18_geo/private/decoded')
    out=Path('work/replay-public');out.mkdir(parents=True)
    raw,panels=prepare(root/'observations.csv.gz',root/'measurement_receipt.json',Path('work/final/observations-three-traits.aesgcm'),out)
    d=panels['final_full']
    assert len(d)==158607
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
    assert (len(taxa),len(c),sum(counts))==(63,7139,154462)
    lab=M.resolve(raw,keys,mp)
    # Regression test only: deterministic first-eight subset must pass
    # exactly the same pair gate as the historical implementation.
    test=[dict(x=t['x'][:8],sector=t['sector']) for t in taxa]
    ii,jj,_=M.climate_pair_indices(np.stack([t['x'] for t in test]),np.array([t['sector'] for t in test]))
    assert set(zip(ii,jj))=={(j,i) for j,i,_ in edges(test)}
    E=edges(taxa)
    allpairs=[(i,j) for i,j,_ in E]
    relative=[(i,j) for i,j,q in E if q]
    plans=[('equal',allpairs,True),('pair_degree',allpairs,False),('fraction',relative,True)]
    fits={};support=[];jack=[]
    for mode,pairs,balanced in plans:
        b,L,deg,kinds=project(taxa,pairs,balanced)
        fits[mode]=(b,L)
        ix=np.flatnonzero(deg)
        support.append(dict(method=mode,pairs=len(pairs),sector_types=kinds,taxa=len(ix),
            cells=sum(len(taxa[i]['x']) for i in ix),records=sum(counts[i] for i in ix),
            min_degree=int(deg[ix].min()),max_degree=int(deg.max()),unmapped=int((lab[ix]=='unmapped').sum())))
        # Fixed scaling, revise degrees and exclude isolated endpoints.
        loo=[]
        for drop in ix:
            remain=[p for p in pairs if drop not in p]
            loo.append(project(taxa,remain,balanced)[0])
        loo=np.stack(loo)
        for j,axis in enumerate(M.B.AXES):
            for k,trait in enumerate(M.TRAITS):
                v=loo[:,j,k]
                jack.append(dict(method=mode,trait=trait,axis=axis,deleted=len(v),lo_beta=v.min(),hi_beta=v.max(),sign_changes=int((v*b[j,k]<=0).sum())))
    print('SUPPORT_JSON',json.dumps(support),flush=True)
    pd.DataFrame(support).to_csv(out/'support.csv',index=False)
    rows=[];diag=[]
    for k,trait in enumerate(M.TRAITS):
        seed=20261208+10000*k
        T=M.H.prepare([dict(z=np.column_stack([t['x'],t['y'][:,k]]),geo=t['geo']) for t in taxa],lab,seed,M.H.M)
        theta,det,dg,var,scale=M.H.estimate(T,True)
        assert dg['converged'] and np.isfinite(theta).all()
        diag.append(dict(trait=trait,range_km=float(scale),boundaries=int(dg['boundaries']),start_gap=float(dg['start_objective_gap']),converged=True))
        for mode,(b,L) in fits.items():
            cv,_=M.projection_cov(T,L,theta,det['nugget'],seed)
            for j,axis in enumerate(M.B.AXES):
                beta=b[j,k];se=np.sqrt(cv[j,j]);delta=norm.ppf(.975)*se
                assert se>0 and np.isfinite(se)
                rows.append(dict(method=mode,trait=trait,axis=axis,beta=beta,se=se,lo=beta-delta,hi=beta+delta,p=2*norm.sf(abs(beta/se))))
    a=pd.DataFrame(rows).merge(pd.DataFrame(jack),validate='one_to_one')
    assert len(a)==45 and a.p.notna().all()
    a['holm15']=a.groupby('method').p.transform(lambda p:multipletests(p,method='holm')[1])
    a.to_csv(out/'all_cells.csv',index=False)
    (out/'diagnostics.json').write_text(json.dumps(diag))
    print('DIAG_JSON',json.dumps(diag))
    print('RESULT_CSV',a.to_csv(index=False),flush=True)
if __name__=='__main__':main()
