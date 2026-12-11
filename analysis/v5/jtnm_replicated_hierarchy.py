"""Source-free depth-balanced diagnostic for the JTNM native hierarchy.
Cross-products estimate squared dependence under independent sampling, not causal effects.
"""
import json
import numpy as np
from analysis.v5.jtnm_native_hierarchy import soft, joint, independent


def leaf(a,b):
    n=len(a)
    assert n==len(b) and n>=2
    j=joint(a,b);x=a.mean(0);y=b.mean(0)
    raw=np.outer(x,y)
    p=(n*raw-j)/(n-1)
    return j,p,x,y


def mix(children):
    # Equal child weights. Correct each diagonal product for finite sample bias.
    j=np.mean([z[0] for z in children],axis=0)
    x=np.mean([z[2] for z in children],axis=0)
    y=np.mean([z[3] for z in children],axis=0)
    p=np.outer(x,y)+sum(z[1]-np.outer(z[2],z[3]) for z in children)/len(children)**2
    return j,p,x,y


def one_half(blocks):
    taxa=[];local=[];regional=[];taxon_net=[];block_net=[]
    for bs in blocks:
        leaves=[leaf(a,b) for a,b in bs]
        tax=mix(leaves);taxa.append(tax)
        middle=np.mean([q[1] for q in leaves],axis=0)
        local.append(tax[0]-middle);regional.append(middle-tax[1])
        taxon_net.append(tax[0]-tax[1])
        block_net.append(np.stack([q[0]-q[1] for q in leaves]))
    glob=mix(taxa)
    between=np.mean([q[1] for q in taxa],axis=0)-glob[1]
    a,b=np.mean(local,axis=0),np.mean(regional,axis=0)
    total=glob[0]-glob[1]
    np.testing.assert_allclose(total,a+b+between,rtol=0,atol=1e-10)
    return dict(taxon=between,regional=b,local=a,pooled=total,
        mean_taxon=np.stack(taxon_net),mean_local=np.stack(block_net),
        mean_regional=np.stack(regional))


def cross_products(a,b):
    return {k:float(np.mean(np.sum(a[k]*b[k],axis=(-2,-1)))) for k in a}


def estimate(blocks):
    # Each taxon has the same number of selected blocks and each block has 32
    # records; independent halves in a synthetic i.i.d. experiment.
    assert len(blocks)>=2 and len(set(map(len,blocks)))==1
    for bs in blocks:
        for a,b in bs:assert len(a)==len(b)==32
    u=one_half([[(a[:16],b[:16]) for a,b in bs] for bs in blocks])
    v=one_half([[(a[16:],b[16:]) for a,b in bs] for bs in blocks])
    return cross_products(u,v)


def simulate(scenario,seed,h):
    rng=np.random.default_rng(seed);out=[]
    for t in range(8):
        bs=[]
        for g in range(4):
            x=rng.normal(size=(32,3));y=rng.normal(size=(32,5))
            if scenario=='taxon_sorting':
                x[:,0]+=(-1)**t*1.5;y[:,0]+=(-1)**t*1.5
            elif scenario=='regional_sorting':
                x[:,0]+=(g-1.5)*1.4;y[:,0]+=(g-1.5)*1.4
            elif scenario=='local_coupling':
                y[:,0]=x[:,0]+rng.normal(0,.3,32)
            elif scenario=='opposite_coupling':
                y[:,0]=(-1)**t*x[:,0]+rng.normal(0,.3,32)
            elif scenario=='nonlinear_coupling':
                y[:,0]=(x[:,0]**2-1)/np.sqrt(2)+rng.normal(0,.3,32)
            bs.append((soft(x,h),soft(y,h)))
        out.append(bs)
    return estimate(out)


def selftest():
    # Corrected independent product equals average of all distinct ordered pairs.
    a=np.array([[.8,.2],[.4,.6],[.1,.9]])
    b=np.array([[.1,.9],[.4,.6],[.9,.1]])
    j,p,*_=leaf(a,b)
    q=np.mean([np.outer(a[i],b[k]) for i in range(3) for k in range(3) if i!=k],axis=0)
    np.testing.assert_allclose(p,q,rtol=0,atol=1e-12)
    np.testing.assert_allclose((j-p).sum(0),0.,atol=1e-12)
    np.testing.assert_allclose((j-p).sum(1),0.,atol=1e-12)
    # A 32-record homogeneous mark yields exactly zero in every component.
    x=np.tile([.8,.2],(32,1));y=np.tile([.2,.8],(32,1))
    z=estimate([[(x,y),(x,y)],[(x,y),(x,y)]])
    assert max(map(abs,z.values()))<1e-20
    print('PASS distinct-pair product, zero coupling and exact hierarchy identities',flush=True)


def main():
    selftest()
    for h in (.6,1.2):
        for scenario in ('independence','taxon_sorting','regional_sorting','local_coupling','opposite_coupling','nonlinear_coupling'):
            r=[simulate(scenario,1000+s,h) for s in range(64)]
            avg={k:float(np.mean([v[k] for v in r])) for k in r[0]}
            sd={k:float(np.std([v[k] for v in r],ddof=1)/8) for k in r[0]}
            print(json.dumps(dict(h=h,scenario=scenario,mean=avg,mc_se=sd)),flush=True)

if __name__=='__main__':main()
