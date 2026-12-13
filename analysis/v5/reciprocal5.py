"""Source-free, aggregate-output estimator for reciprocal climate–phenotype comparisons.
Caller: the authorized original PR259 runner with frozen labels and weights. No I/O,
source acquisition, location output, model fitting, permission or workflow change.
Arms = (integer original5 climate codes, weights, Nx3 native-cut trait labels,
observer IDs, fixed global observer halves). climate axes in caller's AXES order.
"""
import numpy as np
MIN_N,MIN_O=20,10
TOL=1e-9
TRAITS=('chroma','angle','outline')
STATES=np.array(list(np.ndindex(3,3,3)))

def close(a,b):np.testing.assert_allclose(a,b,atol=TOL,rtol=0)
def tv(a,b):return float(.5*np.abs(a-b).sum())
def counts(code,uid,k):
    code=np.asarray(code,int);uid=np.asarray(uid,str)
    n=np.bincount(code,minlength=k)
    pairs=np.unique(np.column_stack((code.astype(str),uid)),axis=0)
    o=np.bincount(pairs[:,0].astype(int),minlength=k)
    return n,o

def eligible(code,uid,k):
    n,o=counts(code,uid,k);return (n>=MIN_N)&(o>=MIN_O)

def normalize(a):
    s=a.sum();return a/s if s>0 else None

def swap(a,b):
    """Input x output probability matrices, identical eligible support, no imputation."""
    a,b=normalize(a),normalize(b)
    if a is None or b is None:raise ValueError('empty joint')
    p,q=a.sum(1),b.sum(1)
    if not ((p>0)&(q>0)).all():raise ValueError('unsupported input')
    h,g=a/p[:,None],b/q[:,None]
    f=np.stack((p@h,q@h,p@g,q@g)) # NN, IN, NI, II
    nn,inn,ni,ii=f;C=.5*(inn-nn+ii-ni);D=.5*(ni-nn+ii-inn);X=ii-inn-ni+nn
    close(f.sum(1),1);close(C+D,ii-nn);close(C.sum(),0);close(D.sum(),0);close(nn,a.sum(0));close(ii,b.sum(0))
    m=np.minimum(p,q);w=m/m.sum();ctv=float(w@(.5*abs(h-g).sum(1)));cm=np.stack((w@h,w@g));assert tv(*cm)<=ctv+TOL
    return {'four':f,'composition':C,'conditional':D,'interaction':X,'common':cm,'common_input_mass':float(m.sum()),'conditional_TV':ctv,'observed_TV':tv(nn,ii),'common_output_TV':tv(*cm)}

def serial(z):return {k:(v.tolist() if isinstance(v,np.ndarray) else v) for k,v in z.items()}

def prepare(a,k):
    c,w,l,u,f=map(np.asarray,a);w=w.astype(float);u=u.astype(str)
    if c.ndim!=1 or w.shape!=c.shape or u.shape!=c.shape or f.shape!=c.shape or l.shape!=(len(c),3):raise ValueError('shape')
    if not (np.isfinite(w).all() and (w>=0).all() and np.isin(f,[0,1]).all() and np.isin(l,[0,1,2]).all() and (c==c.astype(int)).all() and (c>=0).all() and (c<k).all()):raise ValueError('invalid arrays')
    if any(s.strip().lower() in ('','nan','none','<na>') for s in u):raise ValueError('invalid observer')
    keep=w>0;c,w,l,u,f=c[keep].astype(int),w[keep],l[keep].astype(int),u[keep],f[keep]
    return c,w,l,u,f

def subset(a,mask):return tuple(v[mask] for v in a)
def mass(a,k):
    c,w,l,u,f=a
    if w.sum()==0:return np.zeros((k,27))
    s=np.ravel_multi_index(l.T,(3,3,3))
    return np.bincount(c*27+s,w,minlength=k*27).reshape(k,27)/w.sum()

def projection(z,labels,levels):
    out={}
    for key in ('four','composition','conditional','interaction','common'):
        v=z[key];out[key]=np.stack([v[...,labels==i].sum(-1) for i in range(levels)],axis=-1).tolist()
    return out

def global_swap(arms,panelarms,levels):
    k=levels**5
    M=[mass(a,k) for a in arms];P=[mass(a,k) for a in panelarms]
    E=np.logical_and.reduce([eligible(a[0],a[3],k)&(p.sum(1)>0) for a,p in zip(panelarms,P)])
    out={'eligible_climate_count':int(E.sum()),'climate_retained':[float(p[E].sum()) for p in M], 'four_way_common_climate_mass':float(np.minimum.reduce([p.sum(1) for p in P])[E].sum())}
    if not E.any():return dict(out,status='no_climate_support')
    pT=[]
    for a,p in zip(panelarms,P):
        hit=E[a[0]];s=np.ravel_multi_index(a[2][hit].T,(3,3,3))
        pT.append(eligible(s,a[3][hit],27)&(p[E].sum(0)>0))
    T=np.logical_and.reduce(pT)
    out['eligible_trait_count']=int(T.sum());out['rectangular_retained']=[float(p[np.ix_(E,T)].sum()) for p in M]
    out['E_to_T_climate_support']=serial(swap(M[0][E],M[1][E]));out['status']='climate_supported'
    if not T.any():return out
    # Iteratively retain marginal support in the joint rectangle in every panel.
    # Finite monotone masks: no outcome-dependent threshold changes.
    while E.any() and T.any():
        oldE,oldT=E.copy(),T.copy();newE=[];newT=[]
        for a in panelarms:
            states=np.ravel_multi_index(a[2].T,(3,3,3));hit=E[a[0]]&T[states]
            newE.append(eligible(a[0][hit],a[3][hit],k))
            newT.append(eligible(states[hit],a[3][hit],27))
        E &= np.logical_and.reduce(newE);T &= np.logical_and.reduce(newT)
        if np.array_equal(E,oldE) and np.array_equal(T,oldT):break
    if not E.any() or not T.any():return dict(out,rectangle_status='no_rectangle_support')
    A,B=[p[np.ix_(E,T)] for p in M]
    z=swap(A,B);v=swap(A.T,B.T)
    out['rectangle_status']='iteratively_gated_common_rectangle';out['rectangle_retained_final']=[float(A.sum()),float(B.sum())]
    joint27={}
    for key in ('four','composition','conditional','interaction','common'):
        vv=z[key];padded=np.zeros(vv.shape[:-1]+(27,));padded[...,T]=vv;joint27[key]=padded.tolist()
    out['rectangle_E_to_T']={**{k:z[k] for k in ('common_input_mass','conditional_TV','observed_TV','common_output_TV')},'included_trait_states':T.tolist(),'joint27':joint27,'trait_marginals':{t:projection(z,STATES[T,j],3) for j,t in enumerate(TRAITS)}}
    labels=np.array(np.unravel_index(np.flatnonzero(E),(levels,)*5)).T
    # Reverse marginal climate distributions only (no climate-cell arrays exported).
    out['rectangle_T_to_E']={**{k:v[k] for k in ('common_input_mass','conditional_TV','observed_TV','common_output_TV')},'axis_marginals':[projection(v,labels[:,j],levels) for j in range(5)]}
    return out

def axis_contexts(arms,panels,levels,axis):
    """Fixed other-four-axis strata; extreme contrast and all-level sensitivity.
    Exact common-context averaging; each context must pass both E and trait-input
    marginal gates in all four range×observer panels. No per-context export."""
    labels=np.array(list(np.ndindex(*((levels,)*5))))
    k=len(labels);P=[mass(a,k) for a in panels];M=[mass(a,k) for a in arms]
    valid=np.logical_and.reduce([eligible(a[0],a[3],k)&(p.sum(1)>0) for a,p in zip(panels,P)])
    others=[j for j in range(5) if j!=axis]
    ix=np.ravel_multi_index(labels[:,others].T,(levels,)*4)
    out=[]
    for mode,es in [('extremes',[0,levels-1]),('all_levels',list(range(levels)))]:
        candidates=[]
        for ctx in range(levels**4):
            cells=np.flatnonzero((ix==ctx)&np.isin(labels[:,axis],es));cells=cells[np.argsort(labels[cells,axis])]
            if len(cells)!=len(es) or not valid[cells].all():continue
            w=min(float(p[cells].sum()) for p in P)
            candidates.append((cells,w))
        for j,t in enumerate(TRAITS):
            # One grouped observer/record count per context and trait, not one full scan per context.
            context_gates=[]
            for a in panels:
                hit=np.isin(labels[a[0],axis],es)
                code=ix[a[0][hit]]*3+a[2][hit,j]
                context_gates.append(eligible(code,a[3][hit],(levels**4)*3).reshape(-1,3).all(1))
            valid_context=np.logical_and.reduce(context_gates)
            vals=[];wf=[];only=[];wo=[]
            for cells,w in candidates:
                mat=[np.stack([p[cells][:,STATES[:,j]==s].sum(1) for s in range(3)],axis=1) for p in M]
                # Directional contrast with all three trait outcomes, same contexts.
                only.append(np.stack([a/a.sum(1,keepdims=True) for a in mat]));wo.append(w)
                # Reverse needs observed trait support conditional on this context.
                if not valid_context[ix[cells[0]]]:continue
                if any((a.sum(0)<=0).any() for a in mat):continue
                fw=swap(*mat);rv=swap(mat[0].T,mat[1].T)
                # Same positive tail cells only; OR is a descriptive sensitivity,
                # not an odds-ratio estimate with sampling precision.
                ors=[]
                for a in mat:
                    a=a[np.ix_([0,len(es)-1],[0,2])]
                    ors.append(float(np.log(a[0,0])+np.log(a[1,1])-np.log(a[0,1])-np.log(a[1,0])) if (a>0).all() else None)
                vals.append((fw,rv,ors));wf.append(w)
            row={'axis_index':axis,'trait':t,'contrast':mode,'E_supported_contexts':len(only),'E_context_common_mass':float(sum(wo)),'bidirectional_contexts':len(vals),'bidirectional_context_common_mass':float(sum(wf))}
            if only:
                f=np.average(only,axis=0,weights=wo);row['E_to_T_conditional_by_axis_level']=f.tolist();row['high_trait_difference_in_differences']=float((f[1,-1,2]-f[1,0,2])-(f[0,-1,2]-f[0,0,2]))
            if vals:
                for d,name in enumerate(('E_to_T','T_to_E')):
                    row[name]={key:np.average([v[d][key] for v in vals],axis=0,weights=wf).tolist() for key in ('four','composition','conditional','interaction','common','conditional_TV','common_input_mass')}
                    z=row[name];close(np.asarray(z['composition'])+np.asarray(z['conditional']),np.asarray(z['four'])[3]-np.asarray(z['four'])[0])
                usable=[i for i,v in enumerate(vals) if None not in v[2]]
                row['positive_OR_contexts']=len(usable);row['OR_common_mass']=float(sum(wf[i] for i in usable))
                if usable:
                    a=np.average([vals[i][2] for i in usable],axis=0,weights=[wf[i] for i in usable]);row['mean_log_OR_N_I']=a.tolist();row['delta_mean_log_OR']=float(a[1]-a[0])
            out.append(row)
    return out

def analyze(arms,levels=3):
    if len(arms)!=2 or levels not in (3,5):raise ValueError('two arms, 3 or 5 levels')
    arms=[prepare(a,levels**5) for a in arms];seen={}
    for a in arms:
        for u,f in zip(a[3],a[4]):
            if seen.setdefault(u,int(f))!=f:raise ValueError('observer leakage')
    panels=[subset(a,a[4]==h) for h in (0,1) for a in arms]
    if any(len(a[0])==0 for a in panels):return {'status':'empty_observer_panel'}
    # Original gates and context weights fixed across all observer panels. The
    # per-panel evaluations use the SAME full panel support and weights.
    output=[]
    for name,a in [('all',arms),('0',panels[:2]),('1',panels[2:])]:
        z=global_swap(a,panels,levels);z['observer_panel']=name
        z['axis_contexts']=[r for axis in range(5) for r in axis_contexts(a,panels,levels,axis)]
        output.append(z)
    return {'status':'aggregate_descriptive','levels':levels,'summaries':output}
