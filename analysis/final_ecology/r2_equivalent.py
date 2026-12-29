"""Compare compact and archived R2 including the direct Cartesian reference."""
from r2_original_complete import M,prepare
from axis_join import pair,read_axis
from r2_compact import projection
from pathlib import Path
from statsmodels.stats.multitest import multipletests
from scipy.stats import norm
from time import perf_counter
import numpy as np
import pandas as pd
import sys,json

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
    start=perf_counter()
    old,O,s=M.projection(taxa)
    elapsed=perf_counter()-start
    start=perf_counter()
    b,L,u=projection(taxa)
    compact=perf_counter()-start
    assert s==u
    direct,_,_=M.projection(taxa,check_direct=True)
    np.testing.assert_allclose(b,direct,atol=1e-10,rtol=0)
    err=float(abs(np.hstack(O)-np.hstack(L)).max())
    assert err<1e-10
    print('CHECK',panel,expected,s,'max_L',err,'seconds',elapsed,compact)
    rows=[];diag=[]
    for k,trait in enumerate(M.TRAITS):
        seed=20261208+10000*k
        T=M.H.prepare([dict(z=np.column_stack([t['x'],t['y'][:,k]]),geo=t['geo']) for t in taxa],lab,seed,M.H.M)
        theta,det,dg,var,scale=M.H.estimate(T,True)
        assert dg['converged'] and np.isfinite(theta).all()
        diag.append(dict(trait=trait,range_km=float(scale),boundaries=int(dg['boundaries']),start_gap=float(dg['start_objective_gap']),converged=True))
        print('DIAG',diag[-1],flush=True)
        cov,_=M.projection_cov(T,L,theta,det['nugget'],seed)
        ref,_=M.projection_cov(T,O,theta,det['nugget'],seed)
        np.testing.assert_allclose(cov,ref,atol=1e-10,rtol=0)
        for j,axis in enumerate(M.B.AXES):
            def stats(beta,v):
                se=np.sqrt(v[j,j])
                delta=norm.ppf(.975)*se
                return np.array([beta,se,beta-delta,beta+delta,2*norm.sf(abs(beta/se))])
            a=stats(b[j,k],cov)
            original=stats(old[j,k],ref)
            np.testing.assert_allclose(a,original,atol=1e-10,rtol=0)
            assert (a[-1]<.05)==(original[-1]<.05)
            rows.append([panel,trait,axis,*a,*original])
    frame=pd.DataFrame(rows,columns='panel trait axis beta se lo hi p old_beta old_se old_lo old_hi old_p'.split())
    assert len(frame)==15 and not frame.isna().any().any()
    frame['holm15']=multipletests(frame.p,method='holm')[1]
    frame.to_csv(out/'comparison.csv',index=False)
    (out/'diagnostics.json').write_text(json.dumps(diag))
    for line in frame.to_csv(index=False).splitlines():print('ABC_RESULT',line)

if __name__=='__main__':main()
