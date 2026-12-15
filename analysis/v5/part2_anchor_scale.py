"""Exact anchor-balanced semivariances for photographic traits."""
from pathlib import Path
import ctypes as ct
import numpy as np
import pandas as pd
import argparse, os, json, hashlib
from analysis.v5 import part2_coordinate_trait_distance as G
from analysis.v5 import part2_climatic_prediction_test as T
lib=ct.CDLL(str(Path(__file__).with_suffix('.kernel.so').resolve()))
func=lib.pairs
func.argtypes=[ct.c_int]+[ct.c_void_p]*4
func.restype=None
def pairs(ll,y,c):
    a,b=np.radians(ll.T)
    x=np.column_stack([np.cos(a)*np.cos(b),np.cos(a)*np.sin(b),np.sin(a)])
    out=np.zeros((len(x),10,4))
    assert y.shape==(len(x),3) and c.shape==(len(x),5)
    inputs=[np.ascontiguousarray(z,dtype='d') for z in [x,y,c,out]]
    func(len(x),*[v.ctypes.data for v in inputs])
    assert np.all(out[:,:8,0].sum(1)==len(x)-1)
    np.testing.assert_allclose(out[:,:8,1:].sum((0,1))/(len(x)*(len(x)-1)),y.var(0,ddof=1),rtol=1e-9)
    return out
def check():
    ll=np.array([[0.,0],[0.,0],[0.,.04],[0.,11],[0.,12],[0.,179.99],[0.,-179.99],[0.,.3],[0.,3],[0.,30],[0.,76]])
    y=np.random.default_rng(78).normal(size=(len(ll),3))
    c=np.zeros((len(ll),5));c[4]=3
    z=pairs(ll,y,c)
    ref=np.zeros_like(z)
    for i in range(len(ll)):
        for j in range(len(ll)):
            if i==j:continue
            km=G.great_circle_km(np.radians(ll[[i]]),np.radians(ll[[j]]))[0]
            k=int(np.searchsorted(G.DISTANCE_EDGES,km,side='right')-1)
            v=np.r_[1.,.5*(y[i]-y[j])**2]
            ref[i,k]+=v
            if k==4:ref[i,8 if np.linalg.norm(c[i]-c[j])<1 else 9]+=v
    np.testing.assert_allclose(z,ref)
    print('Haversine and variance checks passed')
def verify(path):
    assert set(x.name for x in path.iterdir())=={'scale.csv','receipt.json'}
    r=json.loads((path/'receipt.json').read_text())
    f=pd.read_csv(path/'scale.csv')
    assert r['sha']==G.digest((path/'scale.csv').read_bytes())
    assert len(f)>0 and not G.FORBIDDEN_COLUMNS.intersection(f.columns)
    assert np.isfinite(f.iloc[:,4:].values).all()
    assert f.anchors.min()>=10
    print('Aggregate checks passed',len(f))
def run(args):
    from analysis.v5 import part2_coordinate_trait_inventory as inv
    from analysis.v4 import native_introduced_opportunity as src
    from analysis.v5 import part2_unconditioned_niche_phenotype as U
    joint,counts,issues=G.restored_joint(args,inv,src)
    pre=json.loads(args.reference_preflight.read_text())
    rec=json.loads(args.reference_receipt.read_text())
    land=U.A.background_mesh(src.authority_source(args.authority.read_bytes()))
    joint,land,cl=U.A.apply_original_five_CHELSA(joint,land,source_meta=Path('analysis/v4/environment_source_metadata.json'),work=args.original.parent/'rasters')
    assert cl==rec['original_CHELSA_sources'] and len(joint)==161089
    bl=T.physical_blocks(joint)
    unique,block=np.unique(bl,return_inverse=True)
    W=np.vstack((np.ones(len(unique)),np.random.default_rng(T.seed('global_block_multipliers')).exponential(size=(399,len(unique)))))
    assert T.digest(W.astype('<f8').tobytes())==pre['bootstrap_hash']
    rows=[]; inventory=[]
    for sp in G.SPECIES:
        sel=joint.taxon_name.eq(sp)
        f=joint.loc[sel]
        raw=f[[inv.TRAITS[a][0] for a in G.AXES]].to_numpy(float)
        sd=raw[f.range_state.eq('native')].std(0,ddof=1)
        climate=f[pre['climate_axes']].to_numpy(float)/np.array(pre['targets'][sp]['climate_sd'])
        for arm in ['native','introduced']:
            mask=f.range_state.eq(arm).to_numpy()
            b=block[sel.to_numpy()][mask]
            y=raw[mask]/sd
            n=len(y)
            out=pairs(f.loc[mask,['latitude','longitude']].to_numpy(float),y,climate[mask])
            inventory.append(dict(species=sp,arm=arm,n=n,all_pairs=n*(n-1)//2,unique_blocks=len(np.unique(b))))
            out=np.concatenate([out,out[:,:8].sum(1,keepdims=True)],axis=1)
            names=['0-1','1-10','10-100','100-900','900-2000','2000-5000','5000-10000','10000+','similar','different','all']
            for design,bins in [('primary',[1,4,10]),('gradient',[1,2,3,4,10]),('climate',[1,8,9,10])]+[('available',[k]) for k in range(11)]:
                ix=np.all(out[:,bins,0]>0,axis=1)
                if ix.sum()<10:continue
                bc=np.bincount(b[ix],minlength=len(unique))
                for k in bins:
                    a=out[ix,k]
                    value=a[:,1:]/a[:,0,None]
                    value=np.c_[value,value.sum(1)]
                    for weighting,w in [('anchor',np.ones(len(a))),('block',1./bc[b[ix]]),('pair',a[:,0])]:
                        reps=400 if design in ('primary','climate') and weighting=='anchor' else 1
                        den=np.bincount(b[ix],w,minlength=len(unique))
                        num=np.stack([np.bincount(b[ix],w*v,minlength=len(unique)) for v in value.T],axis=1)
                        vals=(W[:reps]@num)/(W[:reps]@den)[:,None]
                        for rep,z in enumerate(vals):
                            rows.append([sp,arm,design,names[k],rep,int(ix.sum()),int((bc>0).sum()),int(a[:,0].sum()),*z,{'anchor':0,'block':1,'pair':2}[weighting]])
            print('Scored',sp,arm,n,flush=True)
    args.output.mkdir(parents=True,exist_ok=False)
    p=args.output/'scale.csv'
    pd.DataFrame(rows,columns='species arm design band rep anchors blocks directed_pairs color orientation ratio joint weighting'.split()).to_csv(p,index=False)
    T.write_json(args.output/'receipt.json',dict(commit=os.environ.get('GITHUB_SHA'),sha=G.digest(p.read_bytes()),counts=counts,inventory=inventory,bootstrap_hash=pre['bootstrap_hash'],observer_input=False,climate=cl))
    verify(args.output)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    for n in ['reference-preflight','reference-receipt','original','measurements','authority','output','verify']:
        parser.add_argument('--'+n,type=Path)
    parser.add_argument('--self-test',action='store_true')
    args=parser.parse_args()
    if args.self_test:check()
    elif args.verify:verify(args.verify)
    else:run(args)
