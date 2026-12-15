"""R4. Influence of geographic coverage on within-species variation in corolla chroma.

Replay the full three-trait population of PR284/289, then relax recipient
trait completeness with native limits fixed. Export summaries only.
"""
from pathlib import Path
import json
import sys
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

AXES=['chelsa_bio12','chelsa_bio01','chelsa_bio04','chelsa_bio15','chelsa_rsds_mean']
EPS=1.e-8
SEED=20261216
def grid(y,x,d):
    return np.minimum(np.floor((y+90)/d).astype(int),180//d-1)*(360//d)+np.floor(((x+180)%360)/d).astype(int)
def regions(df):
    y=np.minimum(np.floor((df.latitude.values+90)*2).astype(int),359)
    x=np.floor(((df.longitude.values+180)%360)*2).astype(int)
    cells,inv=np.unique(np.c_[y,x],axis=0,return_inverse=True)
    lat=np.deg2rad((cells[:,0]+.5)/2-90);lon=np.deg2rad((cells[:,1]+.5)/2-180)
    xyz=np.c_[np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)]
    pairs=cKDTree(xyz).query_pairs(2*np.sin(500/(2*6371.0088)),output_type='ndarray')
    adj=coo_matrix((np.ones(len(pairs)),(pairs[:,0],pairs[:,1])),shape=(len(cells),)*2).tocsr()
    _,i=connected_components(adj,directed=False)
    ids=i[inv]
    return np.argsort(np.argsort(-np.bincount(ids),kind='stable'))[ids]+1
def groupweights(u,mode):
    if mode=='record':return np.ones(len(u))/len(u)
    _,ind,n=np.unique(u,return_counts=True,return_inverse=True)
    return 1/(len(n)*n[ind])
def ess(w):
    return w.sum()**2/(w@w) if np.any(w>0) else 0.
def calc(x,u,cell,mem,mode,lo,hi,detail=False,diagnostic=None):
    """Recompute eligibility, balance and both variance components after each exclusion."""
    u=np.unique(u,return_inverse=True)[1];k=np.unique(cell,return_inverse=True)[1]
    N=len(k);ng=k.max()+1
    cu=np.unique(k*(N+1)+u,return_inverse=True)[1]
    gc=np.bincount(cu,k).astype(int)//np.bincount(cu)
    base=groupweights(u,mode)
    w=[base*mem,base*(1-mem)]
    def bc(a):return np.bincount(k,a,minlength=ng)
    def valid(w):
        if w.sum()<.05-EPS or ess(w)<20-EPS or ess(np.bincount(u,w))<20-EPS:return False
        return True
    if any(not valid(a) for a in w):return None
    w=[a/a.sum() for a in w]
    p=[bc(a) for a in w]
    eligible=np.ones(ng,bool)
    for a,r in zip(w,p):
        sq_obs=np.bincount(gc,np.bincount(cu,a)**2,minlength=ng)
        eligible&=(r>0)&(r*r>=(5-EPS)*bc(a*a))&(r*r>=(5-EPS)*sq_obs)
    mass=np.minimum(*p)*eligible
    if diagnostic is not None:diagnostic.update(eligible=int(eligible.sum()),shared=mass.sum())
    if mass.sum()<.1-EPS:return None
    m=mass/mass.sum()
    scale=[np.divide(m,r,out=np.zeros(ng),where=r>0) for r in p]
    b=[a*s[k] for a,s in zip(w,scale)]
    if any(not valid(a) for a in b):return None
    cols=np.stack([x,x*x,(x>hi).astype(float),((x>=lo)&(x<=hi)).astype(float)])
    def value(a):
        e=cols@a
        return np.r_[e[1]-e[0]**2,e[2],e[3],e[0]]
    v0,v1=(value(a) for a in b)
    avg=[np.divide(bc(x*a),r,out=np.zeros(ng),where=r>0) for a,r in zip(w,p)]
    vv=[np.divide(bc(x*x*a),r,out=np.zeros(ng),where=r>0)-av**2 for a,r,av in zip(w,p,avg)]
    within=[m@a for a in vv]
    out=dict(variance_pct=100*(v1[0]/v0[0]-1),high_pp=100*(v1[1]-v0[1]),middle_pp=100*(v1[2]-v0[2]),within_pct=100*(within[1]/within[0]-1),
             eligible=int(eligible.sum()),shared=mass.sum(),inside_var=v0[0],outside_var=v1[0],mean_delta=v1[3]-v0[3])
    if not detail:return out
    raw0,raw1=[value(a) for a in w]
    active=m[k]>0
    out.update(records_in_eligible=int(active.sum()),observers_in_eligible=int(np.unique(u[active]).size))
    out.update(n=N,n_observers=len(np.unique(u)),n_cells=ng,max_cell_share=m.max(),cell_ess=ess(m),high_inside=100*v0[1],high_outside=100*v1[1],
        whole_high_pp=100*(raw1[1]-raw0[1]),whole_variance_pct=100*(raw1[0]/raw0[0]-1),
        max_observer_share=max(np.bincount(u,a).max() for a in b),min_observer_ess=min(ess(np.bincount(u,a)) for a in b))
    c=np.flatnonzero(eligible)
    mat=np.array([[np.divide(bc(a*h),r,out=np.zeros(ng),where=r>0)[c] for h in cols] for a,r in zip(w,p)])
    dv=(vv[1]-vv[0])[c];wc=m[c]
    out.update(cells_smaller=int((dv<0).sum()),share_smaller=wc[dv<0].sum(),cell_median_difference=np.median(dv),
           equal_cells_within_pct=100*(vv[1][c].mean()/vv[0][c].mean()-1),equal_cells_high_pp=100*np.mean(mat[1,2]-mat[0,2]))
    np.testing.assert_allclose([a.sum() for a in b],1)
    for a in b:np.testing.assert_allclose(bc(a),m,atol=1e-9)
    return out,wc,mat,np.unique(cell)[c]


METRICS=['variance_pct','high_pp','middle_pp','within_pct']
def sensitivity(x,u,cell,block,mem,mode,lo,hi,base,iterations=2999):
    '''Omit all records from each unit and re-evaluate balance. Keep regional and native definitions fixed.'''
    point,w,mat,touched=base
    per_record=np.isin(cell,touched)
    outputs=[]
    def add(method,vals,n):
        for k in METRICS:
            a=np.array([v[k] for v in vals],float)
            z=dict(method=method,metric=k,estimate=point[k],attempted=n,supported=len(a),unsupported=n-len(a))
            if len(a):
                z.update(minimum=a.min(),maximum=a.max(),q025=np.quantile(a,.025),q50=np.median(a),q975=np.quantile(a,.975),
                     n_positive=int((a>0).sum()),n_negative=int((a<0).sum()),n_sign_change=int((a*point[k]<0).sum()),
                     max_abs_diff=np.max(abs(a-point[k])))
            outputs.append(z)
    for name,unit in [('omit_observer',u),('omit_cell',cell),('omit_5deg_block',block)]:
        if name=='omit_5deg_block' and np.array_equal(cell,block): continue
        vals=[];active=[]
        active_ids=set(unit[per_record])
        for code in np.unique(unit):
            keep=unit!=code
            if not keep.any():continue
            row=calc(x[keep],u[keep],cell[keep],mem[keep],mode,lo,hi)
            if row is not None:
                vals.append(row)
                if code in active_ids:active.append(row)
        add(name,vals,len(np.unique(unit)))
        add(name+"_active",active,len(active_ids))
    # Fixed-support change in relative importance of cells. Same multiplier on the two bands.
    rw=np.random.default_rng(SEED).exponential(size=(iterations,len(w)))*w
    rw/=rw.sum(axis=1,keepdims=True)
    def weighted(v):
        mean=rw@v[0]
        return np.c_[rw@v[1]-mean**2,rw@v[2],rw@v[3],rw@(v[1]-v[0]**2)]
    a,b=[weighted(t) for t in mat]
    v=100*(b-a)
    v[:,[0,3]]/=a[:,[0,3]]
    add('cell_reweight',pd.DataFrame(v,columns=METRICS).to_dict('records'),iterations)
    return outputs

def save(output,dirpath):
    dirpath=Path(dirpath);dirpath.mkdir(exist_ok=True,parents=True)
    for n,rows in output.items():
        df=pd.DataFrame(rows)
        assert not set(df.columns).intersection(['obs_id','user_id','cell','tdwg_level3_code','latitude','longitude','cell_id','location'])
        df.to_csv(dirpath/(n+'.csv'),index=False,float_format='%.12g')


ROOT=Path("work/submission")
PRIV=ROOT/"private"
OUT=ROOT/"part2_r4_influence"
SA="Southern Africa"
NA="North America"
BENCHMARK={
    ("North America", "record", 5): (35982, 55, 0.793115688, 0.253564113, 0.422451443),
    ("North America", "record", 1): (35982, 414, 0.149416685, 0.326270870, -0.179206195),
    ("Southern Africa", "record", 5): (2054, 8, -8.175186866, -2.865437447, -8.418152100),
    ("Southern Africa", "record", 1): (2054, 35, -5.312195198, -2.480552459, -5.386991441),
    ("North America", "observer", 5): (35982, 55, 0.671545138, 0.562165890, 0.489920907),
    ("North America", "observer", 1): (35982, 407, 0.516618706, 0.767864012, 0.920185998),
    ("Southern Africa", "observer", 5): (2054, 7, -8.841881293, -3.354610287, -9.185137257),
    ("Southern Africa", "observer", 1): (2054, 36, -5.382137188, -2.576805376, -5.468356975),
}

def read_cohort():
    """Reuse the original eligibility rule from T.cohort for both species."""
    from analysis.v5 import part2_matched_continuous as A
    from analysis.v5 import v143_part2_raw_observations as R
    assert list(A.AXES)==AXES
    auth=A.authority_source((PRIV/'authority350.zip').read_bytes())
    wild=pd.read_csv(PRIV/'focal_wild.csv.gz',dtype={'obs_id':str,'user_id':str},low_memory=False)
    assert len(wild)==297622 and wild.obs_id.is_unique and wild.user_id.notna().all()
    wild['_cell']=A.angular_cells(wild.latitude,wild.longitude)
    land=A.background_mesh(auth)
    wild,_,_=A.apply_original_five_CHELSA(wild,land,source_meta=Path('analysis/v4/environment_source_metadata.json'),work=PRIV/'rasters')
    measured=A.load_three_axis(PRIV/'original-measured.csv.gz')
    wild=wild.drop(columns=[k for k in measured if k!='obs_id'],errors='ignore').merge(
        measured,on='obs_id',how='left',validate='one_to_one')
    counts={'Cirsium arvense':(45875,40577),'Cirsium vulgare':(30560,44077)}
    assert set(wild.taxon_name)==set(counts)
    for sp,g in wild.groupby('taxon_name'):
        native,introduced=[R.eligible(g.loc[g.range_state==arm]) for arm in A.RANGES]
        assert (len(native),len(introduced))==counts[sp]
        if sp=='Cirsium vulgare':
            assert R.TRAITS[0]=='chroma'
            field=R.cols()[0]
            keep=np.isfinite(g[AXES+[field]].to_numpy(float)).all(axis=1)
            wide=g.loc[g.range_state.eq('introduced') & keep].copy()
            assert introduced.obs_id.isin(wide.obs_id).all()
            result=[]
            for data in (native,introduced,wide):
                data=data.sort_values('obs_id').reset_index(drop=True)
                data['x']=data[field].astype(float)
                assert data.obs_id.is_unique and data.user_id.notna().all()
                result.append(data)
    return result

def climate(sn,wide,mode):
    """Use the native-only climate transformation and soft weights from PR289."""
    from analysis.v5 import part2_unconditioned_niche_phenotype as U
    from analysis.v5.part2_disjunct_local_frequency_redistribution import core,membership
    a,b=U.F.zscale(sn[AXES].to_numpy(float),wide[AXES].to_numpy(float))
    x,y,_=U.pca3(a,b)
    w=groupweights(sn.user_id.values,mode)
    origin,mask,mass=core(U,x,w,.95)
    np.testing.assert_allclose(w@membership(x,origin,mask),mass,atol=EPS)
    return membership(y,origin,mask)

def bridge(base,expanded,c0,c1,degrees,mode):
    """Separate changes in included cells from changes in observations and weights."""
    _,w0,t0,k0=base
    _,w1,t1,k1=expanded
    shared,ix,jx=np.intersect1d(k0,k1,return_indices=True)
    assert len(shared)>0
    meta=dict(mode=mode,degrees=degrees,shared_cells=len(shared),initial_cells=len(k0),
              expanded_cells=len(k1),initial_records_shared=int(np.isin(c0,shared).sum()),
              expanded_records_shared=int(np.isin(c1,shared).sum()),
              new_cells_records=int(np.isin(c1,np.setdiff1d(k1,k0)).sum()),
              new_cells_weight=float(1-w1[jx].sum()))
    rows=[]
    steps=[('initial',w0,t0),('initial_shared',w0[ix],t0[:,:,ix]),
           ('add_records',w0[ix],t1[:,:,jx]),('update_weights',w1[jx],t1[:,:,jx]),
           ('all_eligible',w1,t1)]
    for name,w,t in steps:
        w=w/w.sum()
        mu=t[:,0]@w
        var=t[:,1]@w-mu**2
        high=t[:,2]@w
        rows.append(dict(**meta,step=name,n_cells=len(w),inside_var=var[0],outside_var=var[1],
                         variance_pct=100*(var[1]/var[0]-1),high_pp=100*(high[1]-high[0])))
    for endpoint,old in [(rows[0],base[0]),(rows[-1],expanded[0])]:
        for key in ('variance_pct','high_pp'):
            np.testing.assert_allclose(endpoint[key],old[key],atol=1.e-8)
    return rows

def compare(sn,si,wide):
    lo,hi=sn.x.quantile([.2,.8])
    original=wide.obs_id.isin(si.obs_id).to_numpy()
    assert np.array_equal(wide.obs_id.values[original],si.obs_id.values)
    out=dict(point=[],sensitivity=[],coverage=[])
    err=[]
    a,b=regions(si),regions(wide)
    for mode in ('record','observer'):
        mw=climate(sn,wide,mode)
        for reg,number in [(SA,3),(NA,1)]:
            # Follow the original component when eligibility changes its size rank.
            primary=a==number
            linked=np.unique(b[original][primary])
            assert len(linked)==1
            for degrees in (1,5):
                endpoints=[]
                for sample,data,mask,prob in [('S2',si,primary,mw[original]),
                                              ('chroma',wide,b==linked[0],mw)]:
                    frame=data.loc[mask]
                    x=frame.x.to_numpy()
                    u=np.unique(frame.user_id.to_numpy(),return_inverse=True)[1]
                    cell=grid(frame.latitude.values,frame.longitude.values,degrees)
                    block=grid(frame.latitude.values,frame.longitude.values,5)
                    case=dict(sample=sample,region=reg,mode=mode,degrees=degrees)
                    result=calc(x,u,cell,prob[mask],mode,lo,hi,True)
                    assert result is not None,case
                    row=result[0]
                    if sample=='S2':
                        actual=[len(frame),row['eligible'],row['variance_pct'],row['high_pp'],row['within_pct']]
                        want=BENCHMARK[(reg,mode,degrees)]
                        np.testing.assert_allclose(actual,want,atol=1e-6,rtol=0)
                        err.append(float(np.max(np.abs(np.array(actual)-want))))
                    out['point'].append(dict(**case,**row))
                    if reg==SA:
                        for z in sensitivity(x,u,cell,block,prob[mask],mode,lo,hi,result):
                            out['sensitivity'].append(dict(**case,**z))
                        endpoints.append((result,cell))
                if reg==SA:
                    (r,c),(rr,cc)=endpoints
                    out['coverage'].extend(bridge(r,rr,c,cc,degrees,mode))
    assert len(err)==8
    return out,max(err)

def self_test():
    rng=np.random.default_rng(43)
    y=rng.normal(size=160)+30
    u=np.arange(160)//2
    cell=np.arange(160)//20
    p=np.tile([.2,.3,.7,.8],40)
    for mode in ('record','observer'):
        base=calc(y,u,cell,p,mode,20,35,True)
        assert base[0]['eligible']==8 and base[0]['records_in_eligible']==160
        w=p/p.sum()
        np.testing.assert_allclose(base[0]['inside_var'],w@((y-w@y)**2),atol=1.e-10)
        rev=calc(y,u,cell,1-p,mode,20,35)
        np.testing.assert_allclose(rev['outside_var'],base[0]['inside_var'])
        assert calc(y[:8],u[:8],cell[:8],p[:8],mode,20,35) is None
        test=sensitivity(y,u,cell,cell//2,p,mode,20,35,base,iterations=15)
        assert len(test)==28 and all(r['supported']+r['unsupported']==r['attempted'] for r in test)
        rows=bridge(base,base,cell,cell,1,mode)
        np.testing.assert_allclose([r['variance_pct'] for r in rows],base[0]['variance_pct'])
    print('PASS synthetic eligibility, influence and coverage checks')

def validate():
    assert {p.name for p in OUT.iterdir()}=={'point.csv','sensitivity.csv','coverage.csv','receipt.json'}
    receipt=json.loads((OUT/'receipt.json').read_text())
    assert receipt['max_replay_error']<1e-6 and receipt['source']==161089
    values={'sample':{'S2','chroma'},'mode':{'record','observer'},'region':{NA,SA},
            'metric':set(METRICS),'step':{'initial','initial_shared','add_records','update_weights','all_eligible'},
            'method':{'omit_observer','omit_cell','omit_5deg_block','omit_observer_active',
                      'omit_cell_active','omit_5deg_block_active','cell_reweight'}}
    for name,n in [('point',16),('sensitivity',192),('coverage',20)]:
        f=pd.read_csv(OUT/(name+'.csv'))
        assert len(f)==n and not set(f)&{'obs_id','user_id','cell_id','latitude','longitude','tdwg_level3_code'}
        for col in f.select_dtypes(exclude='number'):
            assert col in values and set(f[col])<=values[col]
        if name=='sensitivity':
            assert (f.supported+f.unsupported==f.attempted).all()
            assert (f.n_sign_change.fillna(0)<=f.supported).all()
            assert (f.region==SA).all()
            assert not f.duplicated(['sample','region','degrees','mode','metric','method']).any()
        else:
            np.testing.assert_allclose(f.variance_pct,100*(f.outside_var/f.inside_var-1),atol=1e-7)
    print('PASS summary rows, labels, variance ratios and support checks')

def main():
    native,primary,wide=read_cohort()
    print('Verified both original S2 species and all three traits. Computing R4 summaries.',flush=True)
    out,error=compare(native,primary,wide)
    OUT.mkdir(parents=True,exist_ok=False)
    save(out,OUT)
    receipt=dict(source=161089,species='Cirsium vulgare',native=len(native),introduced=len(primary),
                 introduced_chroma=len(wide),aggregates_only=True,seed=SEED,draws=2999,
                 max_replay_error=error,benchmark_settings=8,rows={k:len(v) for k,v in out.items()})
    (OUT/'receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
    validate()

if __name__=='__main__':
    if '--self-test' in sys.argv:
        self_test()
    elif '--validate' in sys.argv:
        validate()
    else:
        main()
