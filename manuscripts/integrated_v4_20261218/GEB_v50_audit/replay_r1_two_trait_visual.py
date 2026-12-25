"""Replay R1's already-adopted outline-free sensitivity on the fixed cohort.
Only aggregate KDE grids, bin summaries and taxon names are exported.
No model refit or record-level output.
Run from historical authenticated checkout a1272db... using original source and receipt.
"""
import argparse,json
from pathlib import Path
import numpy as np,pandas as pd
from analysis.v5 import r1_measurement_support_validation as S
D=S.D
def main(source,receipt,out):
    d,prov,taxa,mu,sd,lab=S.setup(source,receipt)
    z=[(t['z']-mu)/sd for t in taxa]
    n=np.array([len(v) for v in z]);assert (len(z),sum(n))==(242,157822)
    clim=[v[:,:5] for v in z]
    g1=D.climate_gram(clim,D.SEEDS[0]);g2=D.climate_gram(clim,D.SEEDS[1])
    C,_,_=D.normalized((g1+g2)/2)
    i,j=np.triu_indices(242,1);c=C[i,j]
    a=[S.marginal(D.hdr(v[:,5:],.25)) for v in z]
    o=np.array([D.trait_pair(a[u],a[v])[1] for u,v in zip(i,j)])
    # Historical trait_pair returns (HDR Jaccard, integrated minimum, ...).
    ref_density=.19660673527425787
    np.testing.assert_allclose(o.std(),ref_density,atol=2e-8,rtol=0)
    np.testing.assert_allclose(c.std(),.13783496011095966,atol=2e-8,rtol=0)
    out.mkdir(parents=True,exist_ok=True)
    rows=[]
    for k in range(10):
        ids=(c>=k/10)&((c<(k+1)/10) if k<9 else (c<=1+1e-8))
        if ids.any():rows.append(dict(n=int(ids.sum()),climate=float(c[ids].mean()),overlap=float(o[ids].mean()),q25=float(np.quantile(o[ids],.25)),q75=float(np.quantile(o[ids],.75))))
    assert sum(t['n'] for t in rows)==29161
    pd.DataFrame(rows).to_csv(out/'pair_bins_2d.csv',index=False)
    # Select examples ONLY on climate affinity and sample support, before looking at floral overlap.
    # Use the same focal taxon if a shared anchor with both bins and >= 40 records exists.
    lo,hi=.05,.65
    candidates=[]
    for u in range(242):
        if n[u]<40:continue
        low=np.flatnonzero((C[u]<.10)&(n>=40)&(np.arange(242)!=u))
        high=np.flatnonzero((C[u]>=.5)&(C[u]<.8)&(n>=40)&(np.arange(242)!=u))
        if len(low) and len(high):
            l=low[np.argmin(abs(C[u,low]-lo))];h=high[np.argmin(abs(C[u,high]-hi))]
            candidates.append((abs(C[u,l]-lo)+abs(C[u,h]-hi),-min(n[u],n[l],n[h]),u,int(l),int(h)))
    if candidates:
        _,_,u,l,h=min(candidates)
        # Taxon names are public taxonomic labels, not original observation identifiers.
        raw=pd.read_csv(source,usecols=['accepted_key','taxon_name'],low_memory=False)
        names=raw.groupby('accepted_key',sort=True).taxon_name.agg(lambda x:x.value_counts().index[0])
        keys=list(d.groupby('accepted_key',sort=True).groups)
        info=[]
        matrix=np.zeros((242,242));matrix[i,j]=o;matrix[j,i]=o
        for label,v in [('anchor',u),('lower',l),('higher',h)]:
            g=a[v]
            np.savez_compressed(out/(label+'_trait_density.npz'),p=g['p'],lo=g['lo'],hi=g['hi'],step=.25)
            info.append(dict(role=label,taxon=str(names.loc[keys[v]]),n=int(n[v]),affinity=float(C[u,v]),overlap=float(matrix[u,v]) if v!=u else 1.0))
        pd.DataFrame(info).to_csv(out/'climate_selected_examples.csv',index=False)
    (out/'receipt.json').write_text(json.dumps(dict(records=157822,taxa=242,pairs=len(o),mean_overlap=float(o.mean()),sd_overlap=float(o.std()),mean_affinity=float(c.mean()),sd_affinity=float(c.std()),reference='a1272dbebde1335b8b9f268603347fe8e5983d40',selection='climate affinity and >=40 records only; no phenotypic outcome used; full cohort model and bins include all taxa'),indent=2))
    print('PASS', (out/'receipt.json').read_text())
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ['source','receipt','out']:p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args();main(a.source,a.receipt,a.out)
