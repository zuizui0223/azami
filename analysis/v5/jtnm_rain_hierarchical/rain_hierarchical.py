"""Bayesian Gaussian rain interaction from authorized block sufficient statistics.
No source retrieval or raw-record I/O. Per-species, standardized continuous traits.
Use `--self-test` for synthetic tests; actual mode requires an authorized JSON.
"""
import argparse, json, math
from pathlib import Path
import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.special import logsumexp
from scipy.stats import t
from scipy.optimize import brentq

NAMES=['intercept','BIO12','BIO15','BIO12_x_BIO15','BIO12_sq','BIO15_sq','BIO01','BIO04','RSDS']
P=len(NAMES); D=2*P
COUNTS={'Cirsium arvense':{'native':45875,'introduced':40577},'Cirsium vulgare':{'native':30560,'introduced':44077}}
RAIN_Q={'Cirsium arvense':[-.658856,.465393],'Cirsium vulgare':[-.654465,.422516]}
SEASON_Q={'Cirsium arvense':[-.834855,0.,.491300],'Cirsium vulgare':[-.925933,0.,.585767]}
AXES=['chroma','angle','outline']; ARMS=['native','introduced']

def design(x):
    """Columns of x: native-standardized BIO12, BIO15, BIO01, BIO04, RSDS."""
    r,s,t0,v,l=np.asarray(x,float).T
    return np.column_stack([np.ones(len(r)),r,s,r*s,r*r,s*s,t0,v,l])

def check_block(b):
    n=b['n']; q=np.asarray(b['xtx'],float); v=np.asarray(b['xty'],float); y=float(b['yty'])
    assert isinstance(n,int) and n>0 and q.shape==(P,P) and v.shape==(P,) and np.isfinite(q).all() and np.isfinite(v).all() and np.isfinite(y)
    assert b['range'] in ARMS and -90<=b['lat']<=90 and -180<=b['lon']<=180
    assert np.allclose(q,q.T,rtol=1e-10,atol=1e-8) and abs(q[0,0]-n)<1e-7*max(n,1)
    # Schur PSD condition also checks joint response moments.
    mat=np.block([[q,v[:,None]],[v[None,:],np.array([[y]])]])
    assert np.linalg.eigvalsh(mat).min()>=-1e-8*max(1,np.linalg.norm(mat,2))
    return n,(q+q.T)/2,v,y

def assemble(blocks):
    assert len(blocks)>1 and len({(b['range'],b['block_id']) for b in blocks})==len(blocks)
    counts={a:0 for a in ARMS}; Q=np.zeros((D,D)); h=np.zeros(D); yy=0.; B=[]; c=[]; ns=[]
    for b in blocks:
        n,q,v,y=check_block(b); d=float(b['range']=='introduced'); M=np.hstack([np.eye(P),d*np.eye(P)])
        Q+=M.T@q@M; h+=M.T@v; yy+=y; B.append(q[0]@M/np.sqrt(n)); c.append(v[0]/np.sqrt(n)); ns.append(n);counts[b['range']]+=n
    assert min(counts.values())>D
    return Q,h,yy,np.asarray(B),np.asarray(c),np.asarray(ns),counts

def corr(blocks,rho):
    if rho==0:return np.eye(len(blocks))
    ll=np.deg2rad(np.array([[b['lat'],b['lon']] for b in blocks]));lat,lon=ll.T
    u=np.column_stack([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)])
    dist=6371.*np.sqrt(np.maximum(0,((u[:,None]-u[None,:])**2).sum(2)))
    arm=np.array([b['range'] for b in blocks]); C=np.exp(-dist/rho)*(arm[:,None]==arm[None,:]);np.fill_diagonal(C,1.)
    assert np.linalg.eigvalsh(C).min()>-1e-10
    return C

def components(blocks,rho):
    Q,h,yy,B,c,n,counts=assemble(blocks);C=corr(blocks,rho)
    ev,U=np.linalg.eigh(np.sqrt(n)[:,None]*C*np.sqrt(n)[None,:]); assert ev.min()>-1e-7;ev=np.maximum(ev,0.)
    return Q,h,yy,U.T@B,U.T@c,ev,int(n.sum()),counts

def conditional(comp,tau,prior_scale=1.):
    Q,h,yy,B,c,ev,N,_=comp
    z=tau*tau*ev;w=z/(1+z);ld=np.log1p(z).sum()
    Qv=Q-B.T@(w[:,None]*B);hv=h-B.T@(w*c);yv=yy-c@(w*c)
    # Symmetric zero-centered priors; range differences have separate, tighter priors.
    sd=np.r_[2.,np.full(P-1,.5),1.,np.full(P-1,.35)]*prior_scale
    p0=sd**-2;Ppost=(Qv+Qv.T)/2+np.diag(p0);F=cho_factor(Ppost)
    V=cho_solve(F,np.eye(D));m=cho_solve(F,hv)
    a=2.+N/2.;b=1.+.5*(yv-hv@m)
    assert b>0 and np.isfinite(b)
    ldP=2*np.log(np.diag(F[0])).sum()
    # Constants independent of tau omitted. Integrate Gaussian coefficients and IG variance.
    logml=-.5*ld-.5*ldP+.5*np.log(p0).sum()-a*np.log(b)
    return m,(V+V.T)/2,a,b,logml

def posterior(comp,step=.1,prior_scale=1.):
    u=np.linspace(-8.,4.,round(12/step)+1);tau=np.exp(u);fit=[conditional(comp,t,prior_scale) for t in tau]
    logw=np.array([f[-1] for f in fit])+u-.5*tau*tau # HalfNormal(1) density times Jacobian
    logw[[0,-1]]-=np.log(2.) # trapezoidal end weights
    w=np.exp(logw-logsumexp(logw));assert w[0]+w[-1]<1e-3,'variance ratio grid boundary mass'
    return tau,w,fit

def contrast(post,c):
    tau,w,f=post;c=np.asarray(c,float);mu=np.array([c@a[0] for a in f]);sd=np.array([np.sqrt(a[3]/a[2]*(c@a[1]@c)) for a in f]);df=2*f[0][2]
    cdf=lambda x:float(w@t.cdf((x-mu)/sd,df));lo=float((mu-100*sd).min());hi=float((mu+100*sd).max());qs=[brentq(lambda x:cdf(x)-p,lo,hi) for p in [.025,.5,.975]]
    return {'median':qs[1],'lo95':qs[0],'hi95':qs[2],'prob_positive':1-cdf(0.),'prob_negative':cdf(0.),'prob_gt_0p1':1-cdf(.1)}

def coef(j,arm):
    c=np.zeros(D)
    if arm!='difference':c[j]=1
    if arm!='native':c[P+j]=1
    return c

def deriv(r,s,arm):return coef(2,arm)+r*coef(3,arm)+2*s*coef(5,arm)

def draw(post,num=30000,seed=1211):
    _,w,f=post;rng=np.random.default_rng(seed);sel=rng.choice(len(w),num,p=w);x=np.empty((num,D))
    for k in np.unique(sel):
        idx=np.flatnonzero(sel==k);m,V,a,b,_=f[k];z=rng.normal(size=(len(idx),D))@np.linalg.cholesky(V).T
        x[idx]=m+z*np.sqrt(2*b/rng.chisquare(2*a,len(idx)))[:,None]
    return x

def support_lookup(support,r,s):
    # No support is asserted if authorized support counts are absent.
    matches=[z for z in support if abs(z['r']-r)<1e-8 and abs(z['s']-s)<1e-8]
    if len(matches)!=1:return False
    q=matches[0]
    return all(q[a][side]['n']>=20 and q[a][side]['blocks']>=3 for a in ARMS for side in ['lower','upper'])

def run(data, *, synthetic=False):
    assert data['schema']=='jtnm-rain-block-v1' and data['cohort']=='S2_161089' and data['weight']=='record' and data['scale']=='native_record_mean_sd'
    species=data['species'];trait=data['trait'];assert species in COUNTS and trait in AXES
    blocks=data['blocks'];_,_,_,_,_,_,counts=assemble(blocks)
    if not synthetic:
        assert counts==COUNTS[species],f'cohort counts differ: {counts}'
        native=[check_block(b) for b in blocks if b['range']=='native']; nn=sum(v[0] for v in native); nx=sum(v[1] for v in native)/nn; ny=sum(v[2][0] for v in native)/nn; ny2=sum(v[3] for v in native)/nn
        ids=[1,2,6,7,8]; assert np.max(np.abs(nx[0,ids]))<1e-5 and np.max(np.abs(np.diag(nx)[ids]-1))<1e-5 and abs(ny)<1e-5 and abs(ny2-1)<1e-5,'native standardization mismatch'
    support=data.get('support',[]);rlo,rhi=RAIN_Q[species];output=[]
    for rho,ps in [(0,1.),(1000,1.),(2000,1.),(0,.5),(0,2.)]:
        comp=components(blocks,rho);po=posterior(comp,.1,ps);fine=posterior(comp,.05,ps)
        a=contrast(po,coef(3,'introduced'));b=contrast(fine,coef(3,'introduced'))
        err=max(abs(a[k]-b[k]) for k in a);assert err<.005,'quadrature grid sensitivity'
        draws=draw(fine);co=[];sl=[];joint=[]
        for arm in ARMS+['difference']:
            co.append({'range':arm,**contrast(fine,coef(3,arm))})
            for s in SEASON_Q[species]:
                for r in [rlo,rhi]:
                    sl.append({'range':arm,'r':r,'s':s,'two_arm_local_support':support_lookup(support,r,s),**contrast(fine,deriv(r,s,arm))})
                if arm!='difference':
                    j=float(((draws@deriv(rlo,s,arm)>0)&(draws@deriv(rhi,s,arm)<0)).mean())
                    joint.append({'range':arm,'s':s,'both_locations_supported':support_lookup(support,rlo,s) and support_lookup(support,rhi,s),'prob_positive_low_negative_high':j,'mcse':float(np.sqrt(j*(1-j)/len(draws)))})
        output.append({'rho_km':rho,'prior_scale':ps,'interaction':co,'derivatives':sl,'joint_reversal':joint,'quadrature_max_difference':err,'tau_boundary_mass':float(fine[1][0]+fine[1][-1])})
    return {'status':'SYNTHETIC_ONLY' if synthetic else 'COMPLETE_MODEL_CONDITIONAL','species':species,'trait':trait,'counts':counts,'results':output,'limitations':['block random intercept, not observer random effect','shared residual variance across ranges','support gate is local 2D not five-variable matching','cross-sectional associations not causal or physiological']}

def self_test():
    rng=np.random.default_rng(721);blocks=[];Xs=[];Ys=[];Z=[];true=np.array([0.,.1,.05,-.25,.05,-.1,.1,0.,0.]);delta=np.array([.15,0.,.05,-.35,0.,0.,0.,0.,0.])
    for j in range(12):
        arm=ARMS[j//6];n=80;X=design(rng.normal(size=(n,5)));d=j//6;Y=X@(true+d*delta)+rng.normal(0,.4)+rng.normal(0,.7,n)
        blocks.append({'range':arm,'block_id':str(j),'lat':-45+10*(j%6),'lon':-100+20*(j%6),'n':n,'xtx':(X.T@X).tolist(),'xty':(X.T@Y).tolist(),'yty':float(Y@Y)})
        Xs.append(np.hstack([X,d*X]));Ys.append(Y);Z.append(np.repeat(j,n))
    X=np.vstack(Xs);y=np.concatenate(Ys);z=np.eye(12)[np.concatenate(Z)];maxerr=0.
    for rho in [0,1000,2000]:
        comp=components(blocks,rho)
        for tau in [.05,.4,1.5]:
            m,V,a,b,ml=conditional(comp,tau);W=np.eye(len(y))+tau*tau*z@corr(blocks,rho)@z.T;F=cho_factor(W);wx=cho_solve(F,X);wy=cho_solve(F,y)
            p0=np.r_[2.,np.full(P-1,.5),1.,np.full(P-1,.35)]**-2;A=X.T@wx+np.diag(p0);V0=np.linalg.inv(A);m0=V0@X.T@wy;b0=1+.5*(y@wy-(X.T@wy)@m0)
            ld=2*np.log(np.diag(F[0])).sum();ml0=-.5*ld-.5*np.linalg.slogdet(A)[1]+.5*np.log(p0).sum()-a*np.log(b0)
            maxerr=max(maxerr,np.max(abs(m-m0)),np.max(abs(V-V0)),abs(b-b0),abs(ml-ml0));assert maxerr<1e-7
    po=posterior(components(blocks,0));fi=posterior(components(blocks,0),.05);c=coef(3,'introduced');s=contrast(fi,c);s0=contrast(po,c);err=max(abs(s[k]-s0[k]) for k in s);assert err<.005 and s['prob_negative']>.99
    dr=draw(fi,30000);mc=float((dr@c<0).mean());assert abs(mc-s['prob_negative'])<.015
    # Null data: both range means/interaction zero exactly. Check sign symmetry.
    null=[dict(b,xty=[0.]*P,yty=float(b['n'])) for b in blocks];nf=posterior(components(null,0));assert abs(contrast(nf,c)['prob_positive']-.5)<1e-9
    # Invariance to order of blocks (sufficient stats only).
    rev=posterior(components(list(reversed(blocks)),0));assert abs(contrast(rev,c)['median']-s0['median'])<1e-10
    full=run({'schema':'jtnm-rain-block-v1','cohort':'S2_161089','weight':'record','scale':'native_record_mean_sd','species':'Cirsium vulgare','trait':'chroma','blocks':blocks},synthetic=True)
    assert full['status']=='SYNTHETIC_ONLY' and len(full['results'])==5 and all(not x['two_arm_local_support'] for z in full['results'] for x in z['derivatives'])
    return {'full_pipeline_sensitivity_specs':len(full['results']),'absent_support_flagged':True,'status':'PASS_SYNTHETIC_ONLY','n_synthetic':len(y),'dense_replay_max_abs_error':float(maxerr),'quadrature_max_abs_error':float(err),'posterior_draw_replay_abs_error':abs(mc-s['prob_negative']),'null_sign_symmetry':True,'order_invariant':True,'empirical_fit':False}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--self-test',action='store_true');p.add_argument('--input',type=Path);p.add_argument('--output',type=Path,required=True);a=p.parse_args();assert a.self_test != (a.input is not None)
    result=self_test() if a.self_test else run(json.loads(a.input.read_text()));a.output.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
