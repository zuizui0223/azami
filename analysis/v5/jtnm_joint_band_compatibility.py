"""Joint compatibility of the same coarse climate response under archived relaxed constraints."""
import argparse,hashlib,json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy.optimize import linprog
from scipy.linalg import block_diag
from jtnm_common_band_bounds import SHA, KEY, TRAITS, LEVELS, EPS, state_bounds
TOL=1e-7

def lp(A,b,bd,M,offset):
    """min 0.5*||Mx+offset||_1 with exact linear margins and box constraints."""
    A,b,M,offset=np.asarray(A),np.asarray(b),np.asarray(M),np.asarray(offset)
    k,n=M.shape
    U=np.vstack((np.column_stack((M,-np.eye(k))),np.column_stack((-M,-np.eye(k)))))
    rhs=np.r_[-offset,offset]
    E=np.column_stack((A,np.zeros((len(b),k))))
    c=np.r_[np.zeros(n),np.full(k,.5)]
    r=linprog(c,A_eq=E,b_eq=b,A_ub=U,b_ub=rhs,bounds=list(bd)+[(0,None)]*k,
        method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
    assert r.success,r.message
    x=r.x[:n];actual=float(.5*np.abs(M@x+offset).sum())
    # Primal/dual arithmetic certificate using HiGHS marginals.
    lower=np.array([0 if v[0] is None else v[0] for v in bd]+[0.]*k)
    upper=np.array([0 if v[1] is None else v[1] for v in bd]+[0.]*k)
    dual=float(b@r.eqlin.marginals+rhs@r.ineqlin.marginals+lower@r.lower.marginals+upper@r.upper.marginals)
    err=max(float(np.max(np.abs(E@r.x-b))),float(np.maximum(U@r.x-rhs,0).max()),abs(actual-r.fun),abs(dual-r.fun))
    assert err<TOL,err
    return max(0.,float(r.fun)),err

def table_system(p,band,bounds):
    n=len(p);j=len(band)
    A=np.vstack((np.kron(np.eye(n),np.ones((1,j))),np.tile(np.eye(j),(1,n))))
    b=np.r_[p,band]
    return A,b,np.asarray(bounds).reshape(n*j,2).tolist()

def analyze(p,q,bn,bi,ln,li,P):
    n,j=len(p),len(bn);k=P.shape[0];sz=n*j
    A,b,bd=table_system(p,bn,ln);B,d,be=table_system(q,bi,li)
    m=np.minimum(bn,bi);alpha=m.sum();assert alpha>0
    m/=alpha
    wn=np.divide(m,bn,out=np.zeros_like(m),where=bn>EPS);wi=np.divide(m,bi,out=np.zeros_like(m),where=bi>EPS)
    C=np.column_stack((np.kron(P,np.diag(wn)),-np.kron(P,np.diag(wi))))
    # TV across states and common-weighted bands; marginal TV after summing bands.
    common,ec=lp(block_diag(A,B),np.r_[b,d],bd+be,C,np.zeros(k*j))
    M=np.kron(np.eye(k),np.ones((1,j)))@C
    marginal,em=lp(block_diag(A,B),np.r_[b,d],bd+be,M,np.zeros(k))
    # Transport native conditional band composition to target band weights.
    # Missing native bands allow arbitrary mass across ALL 27 states, not imputation.
    w=np.divide(bi,bn,out=np.zeros_like(bi),where=bn>EPS);missing=float(bi[bn<=EPS].sum())
    D=np.kron(P,w.reshape(1,j));offset=-P@q
    if missing>EPS:
        A2=block_diag(A,np.ones((1,n)));b2=np.r_[b,missing];bd2=bd+[(0.,missing)]*n
        D=np.column_stack((D,P))
    else:A2,b2,bd2=A,b,bd
    transport,et=lp(A2,b2,bd2,D,offset)
    assert marginal<=common+TOL
    return dict(common_band_mass=alpha,min_conditional_TV=common,min_standardized_marginal_TV=marginal,min_transport_residual_TV=transport,missing_native_band_mass=missing,max_certificate_error=max(ec,em,et))

def exact_bounds(x):return np.stack((x,x),axis=-1)

def test():
    # Coarse climate reweighting with identical conditional state frequencies.
    N=np.array([[.3,.1],[.2,.4]]);I=np.array([[.12,.16],[.08,.64]])
    def check(a,b):return analyze(a.sum(1),b.sum(1),a.sum(0),b.sum(0),exact_bounds(a),exact_bounds(b),np.eye(2))
    r=check(N,I);np.testing.assert_allclose([r['min_conditional_TV'],r['min_standardized_marginal_TV'],r['min_transport_residual_TV']],0,atol=TOL)
    # Opposite state/climate association with identical marginal phenotypes.
    N=np.eye(2)/2;I=np.fliplr(N);r=check(N,I)
    np.testing.assert_allclose([r['min_conditional_TV'],r['min_standardized_marginal_TV'],r['min_transport_residual_TV']],[1,0,0],atol=TOL)
    # Missing native climate band allows unrestricted composition there.
    N=np.array([[.5,0],[.5,0]]);I=np.array([[.25,.5],[.25,0]]);r=check(N,I)
    np.testing.assert_allclose([r['min_conditional_TV'],r['min_transport_residual_TV']],0,atol=TOL)
    print('PASS joint compatibility, cancellation, missing band tests')

def run(source,out):
    test();assert hashlib.sha256(source.read_bytes()).hexdigest()==SHA
    with ZipFile(source) as z:
        assert z.testzip() is None
        rec=json.load(z.open('receipt.json'));d=pd.read_csv(z.open('direction.csv'));m=pd.read_csv(z.open('masses.csv'))
    assert rec['source']==161089 and len(d)==1984 and len(m)==992
    k=KEY[:-1]+['kind','label'];x=d[d.kind=='state'].merge(m,on=k,suffixes=('','_p'),validate='many_to_one');rows=[]
    for key,g in x.groupby(KEY,sort=True):
        meta=dict(zip(KEY,key));whole=g[g.label=='all'].iloc[0];s=g[g.label!='all'].sort_values('label');assert len(s)==27
        p,q=s.reference_mass_p.to_numpy(),s.target_mass_p.to_numpy();np.testing.assert_allclose([p.sum(),q.sum()],[1,1],atol=EPS,rtol=0)
        L,H=whole.reference_record_q05,whole.reference_record_q95
        def arm(name,pm):
            low,high=whole[name+'_record_low_tail'],whole[name+'_record_high_tail'];b=np.array([low,1-low-high,high]);assert b.min()>=0
            bd=np.stack([state_bounds(v,name,L,H) for _,v in s.iterrows()])*pm[:,None,None]
            return b,bd
        bn,ln=arm('reference',p);bi,li=arm('target',q)
        labels=np.array([v.split(':') for v in s.label]);assert labels.shape==(27,3)
        all_parts=[('joint3',np.eye(27))]+[(t,np.stack([labels[:,j]==a for a in LEVELS]).astype(float)) for j,t in enumerate(TRAITS)]
        for part,P in all_parts:
            r=analyze(p,q,bn,bi,ln,li,P)
            rows.append(dict(**meta,partition=part,observed_marginal_TV=float(.5*np.abs(P@(p-q)).sum()),**r))
    a=pd.DataFrame(rows);assert len(a)==256 and not a.duplicated(KEY+['partition']).any()
    for name in ['min_conditional_TV','min_standardized_marginal_TV','min_transport_residual_TV']:
        a[name+'_positive']=a[name]>TOL
    out.mkdir(parents=True,exist_ok=True);a.to_csv(out/'joint_compatibility.csv',index=False)
    r=dict(status='COMPLETE',source=161089,source_sha256=SHA,rows=len(a),LPs=768,max_certificate_error=float(a.max_certificate_error.max()),relaxed_constraints=True,no_new_fit=True,no_causal_inference=True)
    (out/'joint_receipt.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r))
    print(a.groupby(['comparison','adjustment','variable','partition'])[['min_conditional_TV_positive','min_standardized_marginal_TV_positive','min_transport_residual_TV_positive']].sum().to_string())
    print(a[(a.comparison=='introduced_vs_native')&(a.adjustment=='common_availability')&(a.variable=='chelsa_bio15')][['species','background','weight','partition','min_conditional_TV','min_standardized_marginal_TV','min_transport_residual_TV']].to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();run(a.source,a.out)
