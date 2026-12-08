"""V15.5: one integrated regional estimand, keeping both original supports.
No bandwidth, new climate variables, or phenotype representation changes.
Historical support-specific estimates remain exact references, not independent
replicates. Equal support weights fixed before fitting; no selection by signs.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from numba import njit
from analysis.v5 import v146_regional_support_bridge as V
from analysis.v5.v153_support_inference_audit import prepare,r1,gram
from analysis.v4 import s1_h3_climate_analogue_alignment as H

B=399
SEED=20261209

@njit
def resample_medians(z,weights,order):
    # Positive weights, sorted CDF. Equal-weight point computed separately
    # with the original ordinary median, not the weighted-median optimizer.
    n,d=z.shape;out=np.empty((len(weights),d))
    for b in range(len(weights)):
        for j in range(d):
            end=0.
            for k in range(n):end+=weights[b,order[k,j]]
            mid=end/2.;total=0.
            for k in range(n):
                ix=order[k,j];total+=weights[b,ix]
                if total>=mid*(1.-1e-13) or k==n-1:
                    if abs(total-mid)<=abs(mid)*1e-13 and k<n-1:
                        out[b,j]=(z[ix,j]+z[order[k+1,j],j])/2.
                    else:out[b,j]=z[ix,j]
                    break
    return out

def self_test():
    V.self_test()
    rng=np.random.default_rng(119)
    for n in (2,5,20,101):
        z=rng.normal(size=(n,8));m=np.vstack([np.ones(n),rng.uniform(.01,3,(7,n))])
        out=resample_medians(z,m,np.argsort(z,axis=0,kind='stable'))
        np.testing.assert_allclose(out[0],np.median(z,axis=0),atol=1e-12)
        np.testing.assert_allclose(out[1:],np.stack([V.wmedian(z,w) for w in m[1:]]),atol=1e-12)
    x=rng.normal(size=(1,4,8,5));y=rng.normal(size=(1,4,8,3))
    i=np.array([0,1,2]);j=np.array([1,2,3])
    a,b=gram(x,y,np.ones((1,4,8)),np.ones((1,4)),i,j)
    aa,bb=V.signed(x[0],y[0],i,j)
    np.testing.assert_allclose(a[0],aa,atol=1e-12);np.testing.assert_allclose(b[0],bb,atol=1e-12)
    sx=rng.uniform(.5,2,5);sy=rng.uniform(.5,2,3)
    ax,bx=gram(x*sx,y*sy,np.ones((1,4,8)),np.ones((1,4)),i,j)
    np.testing.assert_allclose(ax,a*sx[:,None]*sx[None,:],atol=1e-12)
    np.testing.assert_allclose(bx,b*sx[:,None]*sy[None,:],atol=1e-12)
    print('PASS median, signed-moment and shared-unit checks',flush=True)

def source(d,deg):
    t,picks,_=prepare(d,deg)
    c,_=V.geo_aggregate(d,deg,V.EXTRA);c,scale=V.standardise_cells(c,V.EXTRA)
    sd=np.array([scale['global_sd'][q] for q in V.COLS])
    keys=[]
    for v,(key,g) in zip(t,c.groupby('accepted_key',sort=True),strict=True):
        keys.append(key)
        assert len(v['cell'])==len(g)
        z=(g[list(V.COLS)].to_numpy(float)-np.array([scale['global_mean'][q] for q in V.COLS]))/sd
        np.testing.assert_array_equal(z,v['cell'])
    return dict(taxa=t,picks=picks,keys=np.array(keys),sd=sd,deg=deg)

def joint_weights(designs):
    keys=np.unique(np.concatenate([q['keys'] for q in designs]))
    tax=[t for q in designs for t in q['taxa']]
    obs=np.unique(np.concatenate([t['observer'] for t in tax]))
    blocks=np.unique(np.concatenate([t['block'] for t in tax]))
    rng=np.random.default_rng(SEED)
    tw=np.vstack([np.ones(len(keys)),rng.exponential(size=(B,len(keys)))])
    gw=np.vstack([np.ones(len(blocks)),rng.exponential(size=(B,len(blocks)))])
    ow=np.vstack([np.ones(len(obs)),rng.exponential(size=(B,len(obs)))])
    return keys,obs,blocks,tw,gw,ow

def refit(q,shared):
    keys,obs,blocks,tw,gw,ow=shared
    tt=tw[:,np.searchsorted(keys,q['keys'])]
    vals=[];anchor=[];maxerr=0.
    for i,t in enumerate(q['taxa']):
        ids=np.unique(np.concatenate([p[i] for p in q['picks']]))
        gi=np.searchsorted(blocks,t['block']);oi=np.searchsorted(obs,t['observer'])
        vv=np.zeros((B+1,len(t['cell']),8));aw=np.ones((B+1,len(t['cell'])))
        for j in ids:
            ix=t['members'][j];z=t['z'][ix]
            point=np.median(z,axis=0)
            err=float(np.abs(point-t['cell'][j]).max());maxerr=max(err,maxerr)
            np.testing.assert_allclose(point,t['cell'][j],atol=1e-10,rtol=0)
            # Keep the exact archived cell arithmetic for the point row.
            vv[0,j]=t['cell'][j]
            vv[1:,j]=resample_medians(z,gw[1:,gi[ix]]*ow[1:,oi[ix]],np.argsort(z,axis=0,kind='stable'))
            aw[:,j]=gw[:,gi[t['center'][j]]]
        vals.append(vv);anchor.append(aw)
    print('PASS original cell median check',q['deg'],'max error',maxerr,flush=True)
    return vals,anchor,tt,maxerr

def evaluate(q,vals,anchor,tw,common_sd,source_refit):
    t,picks=q['taxa'],q['picks'];n=len(t)
    sec=np.array([v['sector'] for v in t]);u,v=np.triu_indices(8,1);a,b=np.indices((8,8)).reshape(2,-1)
    ratio=q['sd']/common_sd
    raw=np.zeros((B+1,2,4));common=raw.copy()
    G=np.zeros((B+1,5,5));C=np.zeros((B+1,5,3))
    nc=[];within=set();among=set()
    for ids in picks:
        L=np.stack([v['cell'][ix] for v,ix in zip(t,ids)])
        p,m=H.matched_pairs(L[...,:5],L[...,5:],sec,V.THRESH)
        assert m['status']=='qualified'
        i,j=p['i'],p['j'];among.update(i.tolist());among.update(j.tolist())
        if source_refit:
            Z=np.stack([v[:,ix,:] for v,ix in zip(vals,ids)],axis=1)
            W=np.stack([w[:,ix] for w,ix in zip(anchor,ids)],axis=1)
        else:
            Z=np.broadcast_to(L,(B+1,*L.shape))
            W=np.ones((B+1,n,8))
        for k in (0,1):
            I,J,A,D=(np.arange(n),np.arange(n),u,v) if k==0 else (i,j,a,b)
            mask=np.linalg.norm(L[I[:,None],A,:5]-L[J[:,None],D,:5],axis=-1)<=V.THRESH
            keep=V.qualify(mask,k==0);I,J,mask=I[keep],J[keep],mask[keep]
            if k==0:within.update(I.tolist())
            raw[:,k]+=r1(Z,W,tw,I,J,A,D,mask)
            common[:,k]+=r1(Z*ratio,W,tw,I,J,A,D,mask)
        xx,xy=gram(Z[...,:5],Z[...,5:],W,tw,i,j);G+=xx;C+=xy
        nc.append(len(i))
    raw/=len(picks);common/=len(picks);G/=len(picks);C/=len(picks)
    return dict(raw=raw,common=common,G=G,C=C,G_common=G*ratio[:5,None]*ratio[None,:5],
                C_common=C*ratio[:5,None]*ratio[None,5:],
                pairs=float(np.mean(nc)),within_taxa=len(within),among_taxa=len(among))

def summarize(kind,method,s,beta):
    rows=[]
    for i,scope in enumerate(('within','among')):
        for k,e in enumerate(('joint',)+V.TRAITS):
            z=s[:,i,k];rows.append(dict(target=kind,inference=method,result='R1',scope=scope,axis='',endpoint=e,estimate=z[0],lo=np.quantile(z[1:],.025),hi=np.quantile(z[1:],.975),draws=B))
    for i,ax in enumerate(V.AXES):
        for k,e in enumerate(V.TRAITS):
            z=beta[:,i,k];rows.append(dict(target=kind,inference=method,result='R2',scope='within_taxon_pair',axis=ax,endpoint=e,estimate=z[0],lo=np.quantile(z[1:],.025),hi=np.quantile(z[1:],.975),draws=B))
    return rows

def validate(q,fit,reference,old):
    r=pd.DataFrame(summarize(str(q['deg']),'joint_taxon',fit['raw'],np.linalg.solve(fit['G'],fit['C'])))
    k=['result','scope','axis','endpoint']
    v=reference[(reference.degrees==q['deg'])&(reference.representation=='old')&reference.comparison.isin(['fixed_legacy_labels','fixed_legacy_pairs'])]
    j=r.merge(v,on=k,suffixes=('','_ref'),validate='one_to_one')
    assert len(j)==23
    np.testing.assert_allclose(j.estimate,j.estimate_ref,atol=1e-10,rtol=0)
    z=r[r.result=='R2'].merge(old[(old.degrees==q['deg'])&(old['sample']=='all_cells')&(old['scale']=='within_pair')],left_on=['axis','endpoint'],right_on=['axis','trait'],validate='one_to_one')
    assert len(z)==15
    np.testing.assert_allclose(z.estimate,z.beta,atol=1e-10,rtol=0)
    print('PASS exact original 23 point endpoints',q['deg'],flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument('--self-test',action='store_true')
    for k in ('source','receipt','reference','observer-roster','out'):p.add_argument('--'+k,type=Path)
    a=p.parse_args();self_test()
    if a.self_test:return
    d,prov=V.load_source(a.source,a.receipt,V.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    roster=pd.read_csv(a.source,usecols=['obs_id'],dtype={'obs_id':str})
    obs=pd.read_csv(a.observer_roster,dtype=str)
    assert len(roster)==313350 and roster.obs_id.is_unique and len(obs)==665115 and obs.obs_id.is_unique
    linked=roster.obs_id.map(obs.set_index('obs_id').user_id)
    assert linked.loc[d.index].notna().all()
    d['_observer']=pd.factorize(linked.loc[d.index],sort=False)[0]
    assert (d._observer>=0).all()
    designs=[source(d,deg) for deg in (1,5)]
    assert len(np.intersect1d(designs[0]['keys'],designs[1]['keys']))==31
    shared=joint_weights(designs);reference=pd.read_csv(a.reference/'estimates.csv').fillna('')
    old=pd.read_csv(a.reference/'v143_signed.csv')
    fits={m:[] for m in ('shared_taxon','shared_taxon_geo_observer')}
    diag=[];rows=[]
    for q in designs:
        vals,w,tw,err=refit(q,shared)
        for method in fits:
            f=evaluate(q,vals,w,tw,designs[0]['sd'],method=='shared_taxon_geo_observer')
            fits[method].append(f)
            if method=='shared_taxon':validate(q,f,reference,old)
            rows+=summarize('historical_'+str(q['deg'])+'_own_units',method,f['raw'],np.linalg.solve(f['G'],f['C']))
            rows+=summarize('historical_'+str(q['deg'])+'_common_units',method,f['common'],np.linalg.solve(f['G_common'],f['C_common']))
        diag.append(dict(degrees=q['deg'],taxa=len(q['taxa']),cells=sum(len(t['cell']) for t in q['taxa']),max_cell_median_error=err,mean_eligible_pairs=f['pairs'],within_taxa=f['within_taxa'],among_taxa=f['among_taxa']))
    for method,(a1,a5) in fits.items():
        # Equal support mass, not equal weight per pooled cell and not
        # independent replication. Combine normal equations, not slopes.
        S=(a1['common']+a5['common'])/2
        G=(a1['G_common']+a5['G_common'])/2;C=(a1['C_common']+a5['C_common'])/2
        beta=np.linalg.solve(G,C)
        rows+=summarize('joint_equal_support_mass',method,S,beta)
    out=a.out
    out.mkdir(parents=True,exist_ok=True)
    table=pd.DataFrame(rows);assert len(table)==230 and np.isfinite(table[['estimate','lo','hi']]).all().all()
    table.to_csv(out/'estimates.csv',index=False)
    (out/'receipt.json').write_text(json.dumps(dict(status='JOINT_REGIONAL_DIAGNOSTIC_COMPLETE',source=prov,cohort='original V14.3 domain medians, not same-head',union_taxa=len(shared[0]),overlap_taxa=31,observers=len(shared[1]),geographic_blocks=len(shared[2]),draws=B,seed=SEED,common_units='original 1-degree numerical scales',support_weights=[.5,.5],original_eligibility_and_anchor_draws=True,point_replay='46 original R1/R2 point values',conditional_intervals=True,original_R1_permutation_P_not_recomputed=True,not_single_bandwidth=True,not_independent_replication=True,diagnostic_only=True,designs=diag,no_raw_exports=True),indent=2)+'\n')
    print(table.query("target=='joint_equal_support_mass'").to_csv(index=False),flush=True)
if __name__=='__main__':main()
