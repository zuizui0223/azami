"""Geographic calibration with native cells held out. Aggregate summaries only."""
import numpy as np


def fit(x,w):
    mu=w@x
    d=x-mu
    cov=(d.T*w)@d
    return mu,cov


def outside(x,ix,w):
    # Standardize in the reference only, including for background climate.
    a,b,c=ix
    mu,cov=fit(x[a],w[0])
    sd=np.sqrt(np.diag(cov)).clip(1e-10)
    inv=np.linalg.pinv(cov/np.outer(sd,sd),rcond=1e-7,hermitian=True)
    def dist(q):
        z=(x[q]-mu)/sd
        return ((z@inv)*z).sum(1)
    d=dist(a)
    o=np.argsort(d)
    cut=d[o[np.searchsorted(np.cumsum(w[0][o]),.95)]]
    return [dist(q)>cut for q in (b,c)]


def summarize(results,meta):
    row=dict(**meta,attempts=398,valid=len(results))
    if not results:
        return row
    for name in results[0]:
        v=np.array([s[name] for s in results])
        v=v[np.isfinite(v)]
        if not len(v):
            continue
        row[name+'_n']=len(v)
        row[name+'_lo'],row[name],row[name+'_hi']=np.quantile(v,[.025,.5,.975])
        if name in ('gap_pp','volume_pct','equal_gap_pp','equal_volume_pct','NA_env_gap_pp','native_env_gap_pp'):
            row[name+'_positive']=np.mean(v>0)
    return row


def calibrate(cells,weights,y,grid,env,temp,rain,design):
    focus=temp==0 and rain==2
    if not focus and design!='intersection':
        return []
    out=[]
    for sp,base in [('CA',0),('CV',2)]:
        native=np.concatenate([c[base] for c in cells])
        for size in ([5,10,20] if focus else [5]):
            step=size//5
            blocks=(grid//100//step)*100+grid%100//step
            keys=np.unique(blocks[native])
            rng=np.random.default_rng(330000+temp*1000+rain*100+size+base)
            sub=np.random.default_rng(331000+temp*1000+rain*100+size+base)
            results=[]
            for _ in range(199):
                first=rng.permutation(keys)[:len(keys)//2]
                sets=[np.isin(blocks[c[base]],first) for c in cells]
                for flip in (False,True):
                    keep=[]
                    for c,t,mass in zip(cells,sets,weights):
                        q=c[base]
                        a,b=q[t^flip],q[~(t^flip)]
                        if min(len(a),len(b))>=10:
                            keep.append((a,b,c[base+1],mass))
                    if not keep:
                        continue
                    ix=[np.concatenate([k[j] for k in keep]) for j in range(3)]
                    if min(map(len,ix))<150 or min(len(np.unique(blocks[q])) for q in ix)<3:
                        continue
                    mass=sum(k[3] for k in keep)
                    w=[np.concatenate([np.full(len(k[j]),k[3]/mass/len(k[j])) for k in keep]) for j in range(3)]
                    assert not np.intersect1d(blocks[ix[0]],blocks[ix[1]]).size
                    flags=outside(y,ix,w)
                    b,c=ix[1:]
                    def compare(t,u,p,v):
                        vb=np.linalg.det(fit(y[t],p)[1])
                        vc=np.linalg.det(fit(y[u],v)[1])
                        return 100*(np.sqrt(vc/vb)-1)
                    fb,fc=[100*(v@f) for v,f in zip(w[1:],flags)]
                    r=dict(strata=len(keep),mass=mass,reference=len(ix[0]),held=len(b),NA=len(c),
                           native_out=fb,NA_out=fc,gap_pp=fc-fb,ratio=fc/fb if fb else np.nan,
                           volume_pct=compare(b,c,w[1],w[2]))
                    if focus:
                        # Within each climate stratum thin both evaluation groups to equal n.
                        picks=[[],[]]
                        ew=[]
                        offset=[0,0]
                        for k in keep:
                            n=min(len(k[1]),len(k[2]))
                            ew.append(np.full(n,k[3]/mass/n))
                            for h in range(2):
                                length=len(k[h+1])
                                picks[h].append(offset[h]+sub.choice(length,n,replace=False))
                                offset[h]+=length
                        i,j=map(np.concatenate,picks)
                        e=np.concatenate(ew)
                        r.update(equal_n=len(e),equal_gap_pp=100*(e@flags[1][j]-e@flags[0][i]),
                                 equal_volume_pct=compare(b[i],c[j],e,e))
                        novelty=outside(env,ix,w)
                        for label,f,v,o in zip(('native','NA'),flags,w[1:],novelty):
                            r[label+'_env_out']=100*v[o].sum()
                            gap=np.nan
                            if min(o.sum(),(~o).sum())>=30:
                                gap=100*(np.average(f[o],weights=v[o])-np.average(f[~o],weights=v[~o]))
                            r[label+'_env_gap_pp']=gap
                    results.append(r)
            out.append(summarize(results,dict(species=sp,design=design,temperature=temp,rain=rain,
                                              degrees=size,native_blocks=len(keys))))
    return out
