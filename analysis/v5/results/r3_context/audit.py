"""Equal-depth record-list sensitivity, conditional on recorded links."""
from pathlib import Path
import pandas as pd,numpy as np
p=Path(__file__).parent
def read(name):return pd.read_csv(p/(name+'.csv'),keep_default_na=False)
G=read('geography')
assert (G.groupby(['species','cohort','level','linked'])['count'].sum().reset_index().eval('count == linked',engine='python')).all()
D=read('bee_names'); B=read('bees')
for r in B.itertuples():
    X=D[(D.species==r.species)&(D['mode']==r.mode)&(D.cohort==r.cohort)]
    assert X['count'].sum()==r.records and len(X)==r.names
rng=np.random.default_rng(171217)
rows=[]
for sp,df in D[D['mode']=='same_ecoregion'].groupby('species'):
    for left,right in [('native','novel'),('matched_analog','matched_novel')]:
        for drop in [False,True]:
            a=df[~df.bee.str.split().str[0].isin(['Apis','Bombus'])] if drop else df
            L,R=[np.repeat(q.bee.to_numpy(),q['count'].to_numpy()) for q in [a[a.cohort==k] for k in (left,right)]]
            n=min(len(L),len(R))
            if n==0:continue
            def s(A,B):return 2*len(A&B)/(len(A)+len(B))
            v=[]
            for _ in range(2000):
                A,C=[set(rng.choice(y,n,replace=False)) for y in (L,R)]
                v.append([s(A,C),s({t.split()[0] for t in A},{t.split()[0] for t in C})])
            rows.append([sp,left,right,drop,n,*np.mean(v,axis=0)])
            if left=='native' and not drop:print(sp,sorted(set(L)&set(R)))
pd.DataFrame(rows,columns='species reference target omit_Apis_Bombus depth mean_species mean_genus'.split()).to_csv(p/'depth.csv',index=False)
