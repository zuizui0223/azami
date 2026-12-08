"""Fixed-design audit of original V14.3 and V14.6, using authenticated legacy source.
No selection by signs. Both historical reference frames are audits, not new
primary grains. All 23 R1/R2 endpoints and all 15 auxiliary hybrid slopes.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from numba import njit
from scipy.spatial import cKDTree
from analysis.v5 import v146_regional_support_bridge as V
from analysis.v4 import s1_h3_climate_analogue_alignment as H

@njit
def med(z,base,mult,order,legacy_kernel=True):
    nb,n=mult.shape;d=z.shape[1];ans=np.empty((nb,d))
    for b in range(nb):
        w=base*mult[b]
        for j in range(d):
            # V14.6 uses the total of the cumulative weights in each
            # trait's sorted order, not a separately reduced sum.
            end=0.
            for ii in range(n):
                end+=w[order[ii,j]]
            mid=end/2
            total=0.
            for ii in range(n):
                k=order[ii,j];total+=w[k]
                # Strict first crossing for the historical kernel CDF;
                # unweighted-cell median ties use a symmetric tolerance.
                reached=total>=mid if legacy_kernel else total>=mid*(1-1e-13)
                if reached or ii==n-1:
                    if abs(total-mid)<=1e-13*abs(mid) and ii+1<n:
                        ans[b,j]=(z[k,j]+z[order[ii+1,j],j])/2
                    else:ans[b,j]=z[k,j]
                    break
    return ans

@njit
def r1(z,w,tw,i,j,a,b,m):
    ans=np.zeros((len(z),4))
    for k in range(len(z)):
        den=0.
        for g in range(len(i)):
            ii,jj=i[g],j[g];f=tw[k,ii] if ii==jj else tw[k,ii]*tw[k,jj]
            if f==0:continue
            s=np.zeros(4);t=np.zeros(4);wa=wm=0.
            for n in range(len(a)):
                aa,bb=a[n],b[n];q=w[k,ii,aa]*w[k,jj,bb]
                x=abs(z[k,ii,aa,5]-z[k,jj,bb,5]);y=abs(z[k,ii,aa,6]-z[k,jj,bb,6]);v=abs(z[k,ii,aa,7]-z[k,jj,bb,7])
                d=np.sqrt(x*x+y*y+v*v);s[0]+=q*d;s[1]+=q*x;s[2]+=q*y;s[3]+=q*v;wa+=q
                if m[g,n]:t[0]+=q*d;t[1]+=q*x;t[2]+=q*y;t[3]+=q*v;wm+=q
            for e in range(4):ans[k,e]+=f*(s[e]/wa-t[e]/wm)
            den+=f
        ans[k]/=den
    return ans

def gram(x,y,w,tw,i,j):
    w=w/w.sum(-1,keepdims=True)
    xc=x-np.einsum('btn,btnk->btk',w,x)[:,:,None]
    yc=y-np.einsum('btn,btnk->btk',w,y)[:,:,None]
    xx=np.einsum('btn,btnk,btnl->btkl',w,xc,xc)
    xy=np.einsum('btn,btnk,btnl->btkl',w,xc,yc)
    pw=tw[:,i]*tw[:,j];pw=pw/pw.sum(1,keepdims=True)
    return np.einsum('bg,bgkl->bkl',pw,xx[:,i]+xx[:,j]),np.einsum('bg,bgkl->bkl',pw,xy[:,i]+xy[:,j])

def self_test():
    V.self_test()
    rng=np.random.default_rng(52);z=rng.normal(size=(25,8));w=rng.uniform(.1,2,25);m=rng.uniform(.1,2,(7,25))
    np.testing.assert_allclose(med(z,w,m,np.argsort(z,axis=0,kind='stable')),np.stack([V.wmedian(z,w*a) for a in m]),atol=1e-12)
    # Exact and near-half-weight crossings: use the original sorted CDF.
    z=np.arange(24,dtype=float).reshape(6,4)
    z[:,1]=z[::-1,1]
    for base in (np.ones(6)/6,np.array([1.,1.,1.,1.,1.,1.+1e-14]),np.array([1.,2.,3.,1.,2.,3.])):
        base=base/base.sum()
        np.testing.assert_allclose(med(z,base,np.ones((1,6)),np.argsort(z,axis=0,kind='stable'),True)[0],V.wmedian(z,base),atol=1e-12)
    np.testing.assert_allclose(med(z,np.ones(6)/6,np.ones((1,6)),np.argsort(z,axis=0,kind='stable'),False)[0],np.median(z,axis=0),atol=1e-12)
    x=rng.normal(size=(1,4,8,5));y=rng.normal(size=(1,4,8,3));i=np.array([0,1,2]);j=np.array([1,2,3])
    a,b=gram(x,y,np.ones((1,4,8)),np.ones((1,4)),i,j);aa,bb=V.signed(x[0],y[0],i,j)
    np.testing.assert_allclose(a[0],aa,atol=1e-12);np.testing.assert_allclose(b[0],bb,atol=1e-12)
    print('PASS matched support source-free checks',flush=True)

def prepare(d,deg):
    cells,_=V.geo_aggregate(d,deg,V.EXTRA);cells,scale=V.standardise_cells(cells,V.EXTRA)
    mu=np.array([scale['global_mean'][c] for c in V.COLS]);sd=np.array([scale['global_sd'][c] for c in V.COLS])
    h=111.195*deg/np.sqrt(12);taxa=[]
    for key,c in cells.groupby('accepted_key',sort=True):
        g=d.loc[d.accepted_key.eq(key)].copy().reset_index(drop=True)
        geo=g[['latitude','longitude']].to_numpy(float);pos=V.xyz(geo)
        g['_la']=np.floor((g.latitude+90)/deg).astype(int);g['_lo']=np.floor((g.longitude+180)/deg).astype(int)
        lookup=g.groupby(['_la','_lo'],sort=True).indices
        source=(g[list(V.COLS)].to_numpy(float)-mu)/sd
        coords=[];members=[]
        for aa,bb in c[['_latcell','_loncell']].itertuples(index=False,name=None):
            ii=lookup[aa,bb];coords.append(ii[np.argmax(pos[ii]@pos[ii].mean(0))]);members.append(ii)
        sec=int(np.argmax(np.bincount(H.geographic_sector(c.longitude),minlength=3)))
        b=np.floor((geo+[90,180])/20).astype(int);block=np.clip(b[:,0],0,8)*18+np.clip(b[:,1],0,17)
        taxa.append(dict(z=source,pos=pos,cell=(c[list(V.COLS)].to_numpy(float)-mu)/sd,center=np.array(coords),members=members,sector=sec,observer=g['_observer'].to_numpy(int),block=block))
    assert (len(taxa),len(cells),sum(len(t['z']) for t in taxa))==V.EXPECTED[deg][:3]
    rng=np.random.default_rng(20261109);picks=[np.stack([rng.choice(len(t['cell']),8,replace=False) for t in taxa]) for _ in range(24)]
    return taxa,picks,h

def refit(taxa,picks,h):
    n=len(taxa);B=199;rng=np.random.default_rng(20261209)
    obs=np.unique(np.concatenate([t['observer'] for t in taxa]));blocks=np.unique(np.concatenate([t['block'] for t in taxa]))
    tw=np.vstack([np.ones(n),rng.exponential(size=(B,n))])
    gw=np.vstack([np.ones(len(blocks)),rng.exponential(size=(B,len(blocks)))])
    ow=np.vstack([np.ones(len(obs)),rng.exponential(size=(B,len(obs)))])
    vals=[];anchorweights=[]
    for i,t in enumerate(taxa):
        ids=np.unique(np.concatenate([p[i] for p in picks]));g=np.searchsorted(blocks,t['block']);o=np.searchsorted(obs,t['observer'])
        v=np.zeros((2,B+1,len(t['cell']),8));w0=np.ones((B+1,len(t['cell'])))
        tree=cKDTree(t['pos'])
        for a in ids:
            k0=t['members'][a];center=t['pos'][t['center'][a]]
            k=np.asarray(tree.query_ball_point(center,2*np.sin(3*h/(2*V.R))+1e-12),int)
            ds=2*V.R*np.arcsin(np.clip(np.linalg.norm(t['pos'][k]-center,axis=1)/2,0,1))
            ok=ds<=3*h+1e-8;k,ds=k[ok],ds[ok];wk=np.exp(-.5*(ds/h)**2);wk/=wk.sum()
            for r,ix,weight in ((0,k0,np.full(len(k0),1/len(k0))),(1,k,wk)):
                zz=t['z'][ix];m=gw[:,g[ix]]*ow[:,o[ix]]
                out=med(zz,weight,m,np.argsort(zz,axis=0,kind='stable'),r==1)
                target=t['cell'][a] if r==0 else V.wmedian(zz,weight)
                np.testing.assert_allclose(out[0],target,atol=1e-10,rtol=0)
                out[0]=target;v[r,:,a]=out
            w0[:,a]=gw[:,g[t['center'][a]]]
        vals.append(v);anchorweights.append(w0)
        if (i+1)%10==0:print('PASS shared source refits',i+1,n,flush=True)
    return vals,anchorweights,tw,dict(observers=len(obs),blocks=len(blocks))

def evaluate(taxa,picks,vals,aw,tw):
    n=len(taxa);sec=np.array([t['sector'] for t in taxa]);u,v=np.triu_indices(8,1);a,b=np.indices((8,8)).reshape(2,-1)
    accum={};gs={};support=[]
    for ids in picks:
        legacy=np.stack([t['cell'][q] for t,q in zip(taxa,ids)])
        p,meta=H.matched_pairs(legacy[...,:5],legacy[...,5:],sec,V.THRESH)
        assert meta['status']=='qualified'
        i,j=p['i'],p['j'];W=np.stack([t[:,q] for t,q in zip(aw,ids)],axis=1)
        Z=[np.stack([t[r,:,q,:].transpose(1,0,2) for t,q in zip(vals,ids)],axis=1) for r in (0,1)]
        if Z[0].shape[0]==1 and len(tw)>1:Z=[np.broadcast_to(z,(len(tw),*z.shape[1:])) for z in Z]
        assert Z[0].shape==(len(tw),n,8,8)
        for scope in ('within','among'):
            I,J,A,C=(np.arange(n),np.arange(n),u,v) if scope=='within' else (i,j,a,b)
            mask=np.linalg.norm(legacy[I[:,None],A,:5]-legacy[J[:,None],C,:5],axis=-1)<=V.THRESH
            keep=V.qualify(mask,scope=='within');I,J,mask=I[keep],J[keep],mask[keep]
            for r,name in enumerate(('cell','kernel')):
                k=(name,scope);accum[k]=accum.get(k,0)+r1(Z[r],W,tw,I,J,A,C,mask)
            support.append((scope,len(I)))
        for x,y,name in ((0,0,'cell'),(1,1,'kernel'),(0,1,'cell_climate_kernel_trait'),(1,0,'kernel_climate_cell_trait')):
            xx,xy=gram(Z[x][...,:5],Z[y][...,5:],W,tw,i,j)
            if name not in gs:gs[name]=[xx,xy]
            else:gs[name][0]+=xx;gs[name][1]+=xy
    out={}
    for (n,s),v in accum.items():
        for e,ep in enumerate(('joint',)+V.TRAITS):out[(n,'R1',s,'',ep)]=v[:,e]/len(picks)
    for n,(x,y) in gs.items():
        b=np.linalg.solve(x,y)
        for a,ax in enumerate(V.AXES):
            for e,tr in enumerate(V.TRAITS):out[(n,'R2','within_taxon_pair',ax,tr)]=b[:,a,e]
    for k,v in list(out.items()):
        n,*rest=k
        if n=='kernel':out[('kernel_minus_cell',*rest)]=v-out[('cell',*rest)]
        elif n in ('cell_climate_kernel_trait','kernel_climate_cell_trait'):
            out[(n+'_minus_cell',*rest)]=v-out[('cell',*rest)]
    return out

def rowify(out,deg,method):
    return pd.DataFrame([dict(degrees=deg,inference=method,representation=k[0],result=k[1],scope=k[2],axis=k[3],endpoint=k[4],estimate=v[0],lo=np.quantile(v[1:],.025),hi=np.quantile(v[1:],.975),resamples=len(v)-1) for k,v in out.items()])

def main():
    p=argparse.ArgumentParser();p.add_argument('--self-test',action='store_true')
    for k in ('source','receipt','reference','observer-roster','out'):p.add_argument('--'+k,type=Path)
    a=p.parse_args();self_test()
    if a.self_test:return
    d,prov=V.load_source(a.source,a.receipt,V.EXTRA)
    assert (len(d),d.accepted_key.nunique())==(157822,242)
    roster=pd.read_csv(a.source,usecols=['obs_id'],dtype={'obs_id':str})
    assert len(roster)==313350 and roster.obs_id.is_unique
    original=pd.read_csv(a.observer_roster,dtype=str)
    assert len(original)==665115 and original.obs_id.is_unique
    linked=roster.obs_id.map(original.set_index('obs_id').user_id)
    assert linked.loc[d.index].notna().all()
    d['_observer']=pd.factorize(linked.loc[d.index],sort=False)[0];assert (d._observer>=0).all()
    print('PASS exact private observation-ID join to original observer metadata',flush=True)
    ref=pd.read_csv(a.reference/'estimates.csv').fillna('')
    old=pd.read_csv(a.reference/'v143_signed.csv')
    allq=[];diags=[]
    for deg in (1,5):
        t,picks,h=prepare(d,deg);vals,aw,tw,diag=refit(t,picks,h);diag.update(degrees=deg,h_km=h,taxa=len(t));diags.append(diag)
        dep=evaluate(t,picks,vals,aw,tw);q=rowify(dep,deg,'source_observer_geo_taxon')
        mult=np.random.default_rng(20261112).multinomial(len(t),np.full(len(t),1/len(t)),size=499)
        mt=np.vstack([np.ones(len(t)),mult])
        vp=[v[:,:1] for v in vals];ap=[np.ones((len(mt),v.shape[-1])) for v in aw]
        tax=evaluate(t,picks,vp,ap,mt);qq=rowify(tax,deg,'original_taxon_only')
        key=['result','scope','axis','endpoint'];b=q[q.representation.isin(['cell','kernel'])].copy()
        b['representation']=b.representation.map({'cell':'old','kernel':'smooth'})
        r=ref[(ref.degrees==deg)&ref.representation.isin(['old','smooth'])&ref.comparison.isin(['fixed_legacy_labels','fixed_legacy_pairs'])]
        m=b.merge(r,on=['representation',*key],suffixes=('','_ref'),validate='one_to_one');assert len(m)==46
        np.testing.assert_allclose(m.estimate,m.estimate_ref,atol=1e-10,rtol=0)
        z=qq[(qq.result=='R2')&(qq.representation=='cell')].merge(old[(old.degrees==deg)&(old['sample']=='all_cells')&(old['scale']=='within_pair')],left_on=['axis','endpoint'],right_on=['axis','trait'],suffixes=('','_ref'),validate='one_to_one');assert len(z)==15
        np.testing.assert_allclose(z[['estimate','lo','hi']],z[['beta','lo_ref','hi_ref']],atol=1e-9,rtol=0)
        print('PASS exact original 15 R2 taxon-bootstrap intervals and 46 V14.6 point values',deg,flush=True)
        allq.extend([q,qq])
        print(pd.concat([q,qq]).query("(endpoint=='joint') or (axis=='annual_rain' and endpoint=='angle') or (axis=='precipitation_seasonality' and endpoint=='chroma')").to_csv(index=False),flush=True)
    a.out.mkdir(parents=True,exist_ok=True)
    pd.concat(allq,ignore_index=True).to_csv(a.out/'audit.csv',index=False)
    (a.out/'receipt.json').write_text(json.dumps(dict(status='complete',source=prov,designs=diags,original_source_not_samehead=True,diagnostic_only=True,source_refit_B=199,taxon_bootstrap_B=499,anchor_masks_fixed=True,no_raw_exports=True),indent=2)+'\n')
if __name__=='__main__':main()
