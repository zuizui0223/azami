"""Four-arm continuous hypervolume comparisons, no record-level exports."""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path("work/submission")
CACHE = ROOT/"private"/"four_arm.npz"
LABELS = ("CA_native","CA_NA","CV_native","CV_NA")


def matched(mask, group, context, block, y, env, grid, observer, high, middle, rng, detail=None):
    n = [int((mask & (group == i)).sum()) for i in range(4)]
    result = {f"available_{a}":v for a,v in zip(LABELS,n)}
    cells, raw = [], []
    for k in np.unique(context[mask]):
        common = mask & (context == k)
        ix = [np.flatnonzero(common & (group == i)) for i in range(4)]
        if all(len(q)>=30 and len(np.unique(block[q]))>=3 for q in ix):
            cells.append(ix)
            raw.append(min(len(q)/total for q,total in zip(ix,n)))
    result.update(strata=len(cells),mass=sum(raw),status="unsupported")
    if not cells:
        return result
    weights = np.array(raw)/sum(raw)
    used = np.concatenate([q for cell in cells for q in cell])
    keys, inverse = np.unique(grid[used],return_inverse=True)
    g = np.full(len(group),-1,int)
    g[used] = inverse
    draws = np.vstack((np.ones((1,len(keys))),rng.exponential(size=(999,len(keys)))))
    moments = []
    for i,label in enumerate(LABELS):
        ix = np.concatenate([cell[i] for cell in cells])
        result["records_"+label] = len(ix)
        result["grids_"+label] = len(np.unique(g[ix]))
        estimates = 0.
        for w,cell in zip(weights,cells):
            q = cell[i]
            a = y[q]
            features = np.column_stack((a,(a[:,:,None]*a[:,None,:]).reshape(-1,9),
                                        env[q,9],env[q,7],high[q],middle[q]))
            counts = np.bincount(g[q],minlength=len(keys))
            sums = np.zeros((len(keys),features.shape[1]))
            np.add.at(sums,g[q],features)
            batch = (draws @ sums)/(draws @ counts)[:,None]
            checks = []
            for unit in (observer[q],g[q]):
                _,j,ns = np.unique(unit,return_inverse=True,return_counts=True)
                checks.append(np.average(features,axis=0,weights=1./ns[j]))
            estimates = estimates + w*np.vstack((batch,checks))
        moments.append(estimates)
        for col,v in zip(("tmax","prec","high","middle"),estimates[0,12:]):
            result[col+"_"+label] = v
    m = np.stack(moments)
    cov = m[:,:,3:12].reshape(4,-1,3,3)-m[:,:,:3,None]*m[:,:,None,:3]
    det = np.linalg.det(cov)
    assert np.min(det)>0
    volume = np.sqrt(det)
    area = np.sqrt(np.linalg.det(cov[:,:,::2,::2]))
    result["status"]="ok"
    for k,v in zip(LABELS,volume[:,0]):
        result["volume_"+k] = v
    for i,s in [(0,"CA"),(2,"CV")]:
        result[s+"_area_pct"] = 100*(area[i+1,0]/area[i,0]-1)
        result[s+"_chroma_var_pct"] = 100*(cov[i+1,0,1,1]/cov[i,0,1,1]-1)
    ca,cv = volume[1]/volume[0],volume[3]/volume[2]
    for s,z in [("CA",ca),("CV",cv),("relative",cv/ca)]:
        r = 100*(z-1)
        lo,hi=np.quantile(r[1:1000],[.025,.975])
        for name,value in zip(("record","lo","hi","observer","grid"),(r[0],lo,hi,r[-2],r[-1])):
            result[s+"_"+name] = value
    result["opposite_fraction"] = np.mean((ca[1:1000]<1)&(cv[1:1000]>1))
    if detail is not None:
        from analysis.v5.part2_spatial_volume import partition
        dest, rain, temp, design, hold = detail
        from analysis.v5.part2_native_holdout import calibrate
        hold.extend(calibrate(cells,weights,y,grid,env,temp,rain,design))
        dest.extend(partition(cells,weights,y,grid,observer,result,rain,temp,design))
    return result


def collect(species,x0,ref,n,b,y,users,grid,na,high,p,fixed=None):
    sel = n | na
    data = dict(env=x0[sel],group=(~n[sel]).astype(int),block=np.asarray(b[sel],str),
                y=y[sel],observer=np.asarray(users[sel],str),grid=grid[sel],high=high[sel],
                middle=p[sel,13],cut=np.quantile(ref[:,[9,7]],[1/3,2/3],axis=0))
    if fixed is not None:
        data['cut']=np.asarray(fixed,float)
    if species=="vulgare":
        np.savez(CACHE,**data)
        return
    assert species=="arvense"
    with np.load(CACHE,allow_pickle=False) as old:
        other={k:old[k] for k in old.files}
    CACHE.unlink()
    other['group']+=2
    cuts = np.stack([data.pop("cut"),other.pop("cut")])
    d = {k:np.concatenate((data[k],other[k])) for k in data}
    x = d['env']
    temp,prec = x[:,9],x[:,7]
    assert np.isfinite(x).all()
    native = d['group']%2==0
    other_x = np.delete(x,[7,9],axis=1)
    z=(other_x-other_x[native].mean(0))/other_x[native].std(0)
    pc=z @ np.linalg.svd(z[native],full_matrices=False)[2][:2].T
    a,c=[np.searchsorted(np.quantile(v[native],[1/3,2/3]),v,side='right') for v in pc.T]
    bg=3*a+c
    # Fixed absolute sub-bins with no rounding to species-specific values.
    physical=np.unique(np.column_stack((np.floor(temp/2),np.floor(prec/10))),axis=0,return_inverse=True)[1].ravel()
    rng=np.random.default_rng(330)
    parts=[]
    hold=[]
    rows=[]
    for design in ['intersection','midpoint']:
        for i in range(3):
            for j in range(3):
                def bounds(idx,axis):
                    borders=cuts[:,:,axis]
                    lo=borders[:,idx-1] if idx else np.array([-np.inf])
                    hi=borders[:,idx] if idx<2 else np.array([np.inf])
                    if design=='intersection':
                        return lo.max(),hi.min()
                    return lo.mean(),hi.mean()
                l,h=bounds(i,0)
                u,v=bounds(j,1)
                mask=(temp>=l)&(temp<h)&(prec>=u)&(prec<v)
                for name,ctx in [('band',np.zeros(len(x),int)),('physical',physical),
                                 ('background',bg),('joint',physical*9+bg)]:
                    audit=(parts,j,i,design,hold) if fixed is not None and name=='physical' else None
                    res=matched(mask,context=ctx,rng=rng,detail=audit,**d)
                    rows.append(dict(design=design,temperature=i,rain=j,t_low=l,t_high=h,
                                     p_low=u,p_high=v,adjustment=name,**res))
    if fixed is not None:
        assert len(parts)==324 and len(hold)==28
        pd.DataFrame(hold).to_csv(ROOT/"regional_thermal_hv"/"holdout.csv",index=False)
        pd.DataFrame(parts).to_csv(ROOT/"regional_thermal_hv"/"partition.csv",index=False)
    table=pd.DataFrame(rows)
    assert len(table)==72 and table.status.eq("ok").any()
    table.to_csv(ROOT/"regional_thermal_hv"/"four_arm.csv",index=False)
    print(table.query('temperature==2 and rain==1')[['design','adjustment','status','mass','CA_record','CV_record']])
