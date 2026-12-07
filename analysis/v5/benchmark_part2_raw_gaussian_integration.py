"""Analytical benchmark for the full-record Gaussian HDR integration method.

Two equal isotropic Gaussian densities with known 95% HDR sphere volume
and overlap. Reproduce the frozen proposal size and five fixed seeds.
This is numerical validation only, not an ecological simulation or a
validation of spatial-block inference.
"""
import numpy as np
from scipy.special import gamma, betainc
from scipy.stats import chi2

H=.5
M=16000
Q=.95
SEEDS=tuple(range(20261208,20261213))

def benchmark():
    for d in (3,5):
        rad=H*np.sqrt(chi2.ppf(Q,d))
        V=np.pi**(d/2)/gamma(d/2+1)*rad**d
        for dist in (0.,.8,1.5):
            i=V*betainc((d+1)/2,.5,max(0.,1-(dist/(2*rad))**2)) if dist<2*rad else 0.
            truth=np.array([V,V,i,i/V,i/(2*V-i)])
            results=[];ess=[]
            for seed in SEEDS:
                rng=np.random.default_rng(seed)
                mu=np.zeros(d);mu[0]=dist
                q=np.vstack((rng.normal(0,H,(M,d)),rng.normal(mu,H,(M,d))))
                a=np.exp(-.5*np.sum(q*q,axis=1)/H**2)/(H*np.sqrt(2*np.pi))**d
                b=np.exp(-.5*np.sum((q-mu)**2,axis=1)/H**2)/(H*np.sqrt(2*np.pi))**d
                p=(a+b)/2
                def hdr(f):
                    ix=np.argsort(f,kind="stable")[::-1]
                    w=f[ix]/p[ix]
                    cum=np.cumsum(w)
                    j=min(np.searchsorted(cum,Q*cum[-1]),len(ix)-1)
                    return f>=f[ix[j]]
                A=hdr(a);B=hdr(b);w=1/p
                va=(w*A).mean();vb=(w*B).mean()
                vi=(w*(A&B)).mean();vu=(w*(A|B)).mean()
                results.append([va,vb,vi,vi/vb,vi/vu])
                ess.append(min(w[A].sum()**2/(w[A]@w[A]),w[B].sum()**2/(w[B]@w[B])))
            x=np.array(results)
            print(f"d={d}, shift={dist}: true volume={V:.8f}; true share={truth[3]:.8f}; true Jaccard={truth[4]:.8f}; max rel V err={np.max(abs(x[:,:2]/V-1)):.8f}; max abs share err={np.max(abs(x[:,3]-truth[3])):.8f}; max abs J err={np.max(abs(x[:,4]-truth[4])):.8f}; min ESS={min(ess):.2f}; mean volume={x[:,:2].mean():.8f}; mean share={x[:,3].mean():.8f}")
if __name__=="__main__":
    benchmark()
