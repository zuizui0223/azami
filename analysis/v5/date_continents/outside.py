"""Post hoc sensitivity after excluding Northern America from the introduced range."""
from .run import evaluate, scale, setup, model, weights, ARMS, AXES, METRICS
import numpy as np
import pandas as pd
from pathlib import Path
import os
from types import SimpleNamespace


def summarize(t):
    t=t.copy()
    t['block_id']=pd.factorize(t.block,sort=True)[0]
    t.attrs['n_blocks']=t.block.nunique()
    v,stats=evaluate(t,399)
    v=v[np.isfinite(v).all(axis=(1,2))]
    d,X,f=setup(t)
    raw=f(np.ones(len(t)))
    rows=[]
    for i,k in enumerate(METRICS):
        for j,side in enumerate(ARMS):
            vals=v[1:,i,j]
            rows.append([k,side,raw[i,j],v[0,i,j],*np.quantile(vals,[.025,.975]),len(vals)])
    q=weights(X,d,np.ones(len(t)),model())
    diagnostics=[]
    for key in ['tdwg_level3_code','block']:
        codes=t[key].to_numpy()
        fixed=[]
        refits=[]
        for code in np.unique(codes[d==1]):
            keep=(d==0)|(codes!=code)
            m,z,g=setup(t[keep])
            fixed.append(g(q[keep])[:,1])
            refits.append(g(weights(z,m,np.ones(len(m)),model()))[:,1])
        for label,array in [('fixed',np.array(fixed)),('refit',np.array(refits))]:
            assert np.isfinite(array).all()
            for j,k in enumerate(METRICS):
                diagnostics.append([key,label,k,len(array),array[:,j].min(),array[:,j].max(),sum(array[:,j]>0)])
    return pd.DataFrame(rows,columns=['metric','arm','raw','estimate','low','high','draws']),pd.DataFrame(diagnostics,columns=['unit','mode','metric','n','minimum','maximum','positive'])


def main():
    from ..part2_vulgare_overlap import restore,P
    root=Path('work/submission/private')
    f=restore(SimpleNamespace(original=root/'original.zip.enc',measurements=root/'measurements.zip.enc',authority=root/'authority.zip'))
    for key in ('AZAMI_METADATA_KEY','AZAMI_MEASUREMENTS_KEY'):
        os.environ.pop(key,None)
    t=f.loc[f.taxon_name.eq('Cirsium vulgare')].copy()
    t['block']=P.physical_blocks(t)
    assert len(t)==89810 and t.native_primary.sum()==37104
    t,sd=scale(t[AXES+['block','latitude','longitude','tdwg_level3_code','range_state','tdwg1','observed_on','corolla_lab_chroma_median']])
    target=t[~(t.range_state.eq('introduced')&t.tdwg1.eq(7))]
    assert len(target)==46888
    summary,support=summarize(target)
    baseline=pd.read_csv('analysis/v5/results/date_continents/omissions.csv').set_index('stage').loc['remove_introduced_7']
    for r in summary.itertuples():
        np.testing.assert_allclose(r.estimate,baseline[r.metric+'_'+r.arm],atol=1e-5)
    for label,df in [('outside',summary),('sensitivity',support)]:
        df.to_csv(label+'.csv',index=False,float_format='%.12g')
        for line in Path(label+'.csv').read_text().splitlines():
            print('RESULT_'+label+' '+line)


if __name__=='__main__':
    main()
