"""Hierarchical observer/cell weighted KDE, with spatial-block weight perturbations.
R3 comparison of densities, not a regression on mean phenotype or a mechanistic test.
"""
import argparse,json,sys
from pathlib import Path
import numpy as np,pandas as pd
D=Path(__file__).resolve().parent
for p in (D.parent/'orientation_production',D.parent/'axis_reanalysis'):sys.path.insert(0,str(p))
from production import unseal
from adopt_r3 import density,H
MC=8192
BOOT=499
def weight(g):
    # Equal 1-degree cells per range; equal observers within cell;
    # equal photos/observations within observer-cell. No phenotype-based weight.
    a=np.floor(g.latitude.to_numpy()+90).clip(0,179).astype(int)
    b=np.floor(g.longitude.to_numpy()+180).clip(0,359).astype(int)
    cell=a*360+b
    q=pd.DataFrame({'cell':cell,'observer':g.user_id.to_numpy()})
    n=q.groupby(['cell','observer']).observer.transform('size').to_numpy()
    u=q.groupby('cell').observer.transform('nunique').to_numpy()
    w=1/(len(np.unique(cell))*u*n)
    assert np.isclose(w.sum(),1) and np.isfinite(w).all()
    block=(a//10)*36+b//10
    return w,block,len(np.unique(cell))
def block_density(Z,x,w,block):
    mats=[];mass=[]
    for k in np.unique(block):
        ii=block==k;mats.append(density(Z,x[ii],w[ii]));mass.append(w[ii].sum())
    D=np.stack(mats,axis=1);mass=np.asarray(mass)
    assert np.isclose(mass.sum(),1)
    return D,mass
def overlap(g,h,proposal):
    # Importance-normalized densities; works for both base and perturbed block weights.
    U=g/proposal[:,None];V=h/proposal[:,None]
    assert np.isfinite(U).all() and np.isfinite(V).all() and (U.mean(0)>0).all() and (V.mean(0)>0).all()
    ans=np.minimum(U/U.mean(0),V/V.mean(0)).mean(0)
    return ans
def integrate(x,t,w,v,b,c,seed):
    rng=np.random.default_rng(seed)
    Z=np.vstack([x[rng.choice(len(x),MC,p=w)]+H*rng.standard_normal((MC,x.shape[1])),
                 t[rng.choice(len(t),MC,p=v)]+H*rng.standard_normal((MC,t.shape[1]))])
    X,xm=block_density(Z,x,w,b);Y,ym=block_density(Z,t,v,c)
    f=X.sum(1);g=Y.sum(1);proposal=(f+g)/2
    assert (proposal>0).all()
    point=float(overlap(f[:,None],g[:,None],proposal)[0])
    # Common MC quadrature for the 499 independent range-level block perturbations.
    rw=rng.exponential(size=(len(xm),BOOT));sw=rng.exponential(size=(len(ym),BOOT))
    rw/=xm@rw;sw/=ym@sw
    samples=[]
    for j in range(0,BOOT,32):
        samples.extend(overlap(X@rw[:,j:j+32],Y@sw[:,j:j+32],proposal).tolist())
    lo,hi=np.quantile(samples,[.025,.975])
    # Integration precision diagnostic from the two proposal halves, not a CI.
    halves=[float(overlap(f[z,None],g[z,None],proposal[z])[0]) for z in (slice(0,None,2),slice(1,None,2))]
    return dict(overlap=point,lo_block_weight=float(lo),hi_block_weight=float(hi),mc_split_gap=float(abs(halves[0]-halves[1])),native_blocks=len(xm),introduced_blocks=len(ym),mc_points=len(Z),draws=BOOT)
def main():
    p=argparse.ArgumentParser()
    for k in ('source','combined','out'):p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--species',choices=['arvense','vulgare'],required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    from analysis.v5 import part2_availability_standardized_niche as M
    A,F=M.A,M.F
    d=unseal(a.source/'focal-source.aesgcm','orientation-all-focal-source-v1',{'obs_id':str,'user_id':str})
    q=unseal(a.combined/'three-new.aesgcm','azami-all-three-new-v1',{'obs_id':str})
    cols=['new_chroma','new_angle','new_outline']
    d=d[d.taxon_name=='Cirsium '+a.species].join(q.set_index('obs_id')[cols],on='obs_id',validate='one_to_one')
    ok=np.isfinite(d[list(A.AXES)+['latitude','longitude']+cols].to_numpy(float)).all(1)&d.new_angle.between(0,180)&d.new_chroma.ge(0)&d.new_outline.gt(0)
    d=d[ok].copy();assert d.obs_id.is_unique and d.user_id.notna().all()
    sn,si=[d[d.range_state==k] for k in A.RANGES]
    assert (len(sn),len(si))==({'arvense':(42529,38185),'vulgare':(29865,44115)}[a.species])
    w,b,nc=weight(sn);v,c,ic=weight(si)
    rows=[]
    for j,(name,fields) in enumerate((('floral3',cols),('annual_climate5',list(A.AXES)))):
        x,t=F.zscale(sn[fields].to_numpy(float),si[fields].to_numpy(float))
        ans=integrate(x,t,w,v,b,c,20261229+100*j+(a.species=='vulgare'))
        row=dict(species='Cirsium '+a.species,dimension=name,native=len(sn),introduced=len(si),native_cells=nc,introduced_cells=ic,**ans)
        rows.append(row);print('R3_HIERARCHICAL',json.dumps(row),flush=True)
        pd.DataFrame(rows).to_csv(a.out/'weighted_overlap.csv',index=False)
    print('R3_HIERARCHICAL_ALL',json.dumps(rows),flush=True)
if __name__=='__main__':main()
