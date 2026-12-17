"""R3 continuous distance to native distributions. Only aggregate outputs."""
import sys
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from scipy.spatial import cKDTree
from scipy.special import logsumexp

def rarity(x,y,loo=False):
    # Negative log density up to a dimension-specific constant, native SD bandwidth 0.5.
    out=[]
    for j in range(0,len(y),128):
        d=cdist(y[j:j+128],x,'sqeuclidean')
        if loo: d[np.arange(len(d)),j+np.arange(len(d))]=np.inf
        out.extend(np.log(len(x)-int(loo))-logsumexp(-2*d,axis=1))
    return np.array(out)

def within(mat,codes,w):
    k=np.unique(codes,return_inverse=True)[1].ravel()
    sums=np.bincount(k,weights=w)
    return mat-np.column_stack([np.bincount(k,weights=w*v)[k]/sums[k] for v in mat.T])

def model(data,ecode,blocks,weights,idx,fe):
    from scipy.stats import rankdata
    mat=rankdata(data[:,idx],axis=0)
    mat=(mat-mat.mean(0))/mat.std(0)
    v=within(mat,ecode if fe else np.zeros(len(mat)),weights)
    y,X=v[:,0],v[:,1:]
    q=np.sqrt(weights)[:,None]*X
    if np.linalg.matrix_rank(q)<X.shape[1]:return 'rank deficient'
    def fit(a):return np.linalg.lstsq(q[a],(np.sqrt(weights)*y)[a],rcond=None)[0]
    coef=fit(slice(None))
    # Cluster sandwich conditional on native densities and ecoregion assignments.
    def se(g):
        k=np.unique(g,return_inverse=True)[1].ravel()
        U=X*(weights*(y-X@coef))[:,None]
        S=np.column_stack([np.bincount(k,weights=u) for u in U.T])
        inv=np.linalg.inv(q.T@q)
        return np.sqrt(np.sum((S@inv)**2,axis=0)*len(S)/max(1,len(S)-1))
    return dict(beta=np.round(coef,5).tolist(),se5=np.round(se(blocks),5).tolist(),
                seEco=np.round(se(ecode),5).tolist(),condition=round(float(np.linalg.cond(q)),2),
                residual_sd=np.round(np.sqrt(np.average(v**2,weights=weights,axis=0)),4).tolist())

def test():
    a=np.arange(3.)[:,None]
    np.testing.assert_allclose(rarity(a,a,True)[1],2.)
    assert rarity(a,[[7]])[0]>rarity(a,[[1]])[0]
    x=np.random.default_rng(5).normal(size=(500,5));x[:,0]=x[:,1]
    m=model(x,np.arange(500)%21,np.arange(500)%12,np.ones(500),[0,1,2,3],True)
    assert abs(m['beta'][0]-1)<1e-6
    print("R3 synthetic tests passed")

def run(sp,sn,si,lab,x,t,h0,h1,e1,y,z,dist):
    print('computing',sp,flush=True)
    cr=rarity(x,t);tr=rarity(y,z)
    # Empirical low-density flags, NOT the original R hypervolume boundary.
    tc=np.quantile(rarity(y,y,True),.95)
    cc=np.quantile(rarity(x,x,True),.95)
    geo=np.log1p(R.km(cKDTree(R.unit(sn.latitude,sn.longitude)).query(R.unit(si.latitude,si.longitude))[0]))
    known=(h1>=0)&(e1[:,0]!=ECO.MISSING)
    donors=np.unique(h0[h0>=0])
    data=np.column_stack([tr,cr,geo]+[d[:,donors].mean(1)[h1] for d in (dist[0],dist[2])])
    assert np.isfinite(data).all()
    blocks=np.floor((si.latitude.to_numpy()+90)/5)*100+np.floor((si.longitude.to_numpy()+180)/5)
    print('SUPPORT',sp,len(sn),len(si),known.sum(),'nativeHex',len(donors),'targetHex',len(np.unique(h1[known])),'eco',len(np.unique(e1[known,0])),'blocks',len(np.unique(blocks[known])),flush=True)
    for name,mask in [('all',np.ones(len(si),bool)),('joint',known),('core_out',lab==1),('core_out_joint',(lab==1)&known),('KDE_out',cr>cc),('KDE_in',cr<=cc)]:
        print('TAIL',sp,name,int(mask.sum()),int(((tr>tc)&mask).sum()),flush=True)
    users=si.user_id.to_numpy()
    for name,mask in [('all',np.ones(len(si),bool)),('joint',known)]:
        u=np.unique(users[mask],return_inverse=True)[1].ravel()
        for key,w in [('obs',np.ones(len(u))),('user',1/np.bincount(u)[u])]:
            for stage,idx,fe in [('clim',[0,1],False),('dist',[0,1,2],False),('eco',[0,1,2],True),('tax',[0,1,2,3],True),('phy',[0,1,2,4],True)]:
                if name=='all' and stage not in ('clim','dist'):continue
                print('R3',sp,name,key,stage,model(data[mask],e1[mask,0],blocks[mask],w,idx,fe),flush=True)

if __name__=='__main__' and '--test' in sys.argv:
    test();sys.exit(0)
from analysis.v5.part2_biotic_distribution_response import T,A,N,F,R,C,ECO,B,OUT,Path

def main():
    OUT.mkdir(parents=True,exist_ok=True);T.OUT=OUT
    grid,pr,tree,shared=T.source()
    assert len(shared)==3369 and len(grid)==2647
    auth=A.authority_source((A.ROOT/"private/authority350.zip").read_bytes())
    wild=pd.read_csv(A.ROOT/"private/focal_wild.csv.gz",dtype={"obs_id":str,"user_id":str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild["_cell"]=A.angular_cells(wild.latitude,wild.longitude)
    ref_ids=wild.sort_values("obs_id").drop_duplicates(["taxon_name","range_state","_cell","user_id"]).obs_id
    assert len(ref_ids)==144178
    land=A.background_mesh(auth)
    wild,land,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path("analysis/v4/environment_source_metadata.json"),work=A.ROOT/"private/rasters")
    measured=A.load_three_axis(A.ROOT/"private/original-measured.csv.gz")
    wild=wild.drop(columns=[k for k in measured if k!="obs_id"],errors="ignore").merge(measured,on="obs_id",how="left",validate="one_to_one")
    items=[];sites=set()
    for sp,f in wild.groupby("taxon_name",sort=True):
        env,_=N._background_species_audit(auth,land.dropna(subset=list(N.VARIABLES)),sp,land)
        sn,si,lab,x,t=T.cohort(sp,f.sort_values("obs_id",kind="stable"),env,ref_ids)
        frame=pd.concat((sn,si),ignore_index=True);n=len(sn)
        ab,dates=B.exposure(frame);assert np.isfinite(ab).all()
        mu,sd=B.scale_exposure(ab[:n],C.cellweights(sn));ab=(ab-mu)/sd
        a,b=T.assign(grid,sn),T.assign(grid,si);sites.update(a);sites.update(b)
        eco,rc=ECO.assign(frame,C.ECO_ROOT);assert rc["status"]=="SOURCE_GATE_PASSED"
        items.append((sp,sn,si,lab,x,t,ab[:n],ab[n:],a,b,eco[:n],eco[n:]))
    assert sum(len(k[1])+len(k[2]) for k in items)==161089
    dist,row=T.distances(pr,tree,shared,sorted(sites-{""}))
    out={k:[] for k in ("folds","support","context","scores","gains","mean_profiles")}
    for i,(sp,sn,si,lab,x,t,s,u,a,b,e0,e1) in enumerate(items):
        h0=np.array([row.get(k,-1) for k in a]);h1=np.array([row.get(k,-1) for k in b])
        y,z=F.zscale(sn[R.cols()].to_numpy(float),si[R.cols()].to_numpy(float))
        run(sp,sn,si,lab,x,t,h0,h1,e1,y,z,dist)
if __name__=='__main__':main()
