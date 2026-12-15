"""Exact five-axis Euclidean nearest-neighbour means, including boundary ties.
Requires NumPy and a system C++17 compiler. No record-level I/O.
"""
import ctypes
import functools
import subprocess
import tempfile
from pathlib import Path
import numpy as np

_CPP = r"""
#include <algorithm>
#include <cmath>
#include <vector>
#include <array>
#include <limits>
#include <numeric>
#include <cstdint>
using namespace std;
constexpr int D=5, LEAF=96;
struct Node {
    int start,end,left=-1,right=-1;
    double lo[D],hi[D];
    double bound(const double *z) const {
        double d=0;
        for(int j=0;j<D;j++) {
            const double t=max(max(lo[j]-z[j],z[j]-hi[j]),0.);
            d+=t*t;
        }
        return d;
    }
};
struct Entry{double d;int i;};
struct KD {
    const double *x,*y;
    int n,k,used,next;
    vector<int> order;
    vector<Node> nodes;
    array<vector<double>,D> axes;
    vector<Entry> cand;
    vector<double> values;
    double cap;
    KD(int n_,int k_,const double *x_,const double *y_):
        x(x_),y(y_),n(n_),k(k_),order(n),cand(n),values(n){
        iota(order.begin(),order.end(),0);
        create(0,n);
        for(int j=0;j<D;j++){
            axes[j].resize(n);
            for(int i=0;i<n;i++)axes[j][i]=x[D*order[i]+j];
        }
    }
    int create(int s,int e){
        Node b;
        b.start=s;b.end=e;
        for(int j=0;j<D;j++) b.lo[j]=b.hi[j]=x[D*order[s]+j];
        for(int i=s+1;i<e;i++)for(int j=0;j<D;j++){
            const double v=x[D*order[i]+j];
            b.lo[j]=min(b.lo[j],v);b.hi[j]=max(b.hi[j],v);
        }
        const int id=nodes.size();
        nodes.push_back(b);
        if(e-s>LEAF){
            int dim=0;
            for(int j=1;j<D;j++) if(b.hi[j]-b.lo[j]>b.hi[dim]-b.lo[dim])dim=j;
            const int m=(s+e)/2;
            nth_element(order.begin()+s,order.begin()+m,order.begin()+e,
                [&](int p,int q){return x[D*p+dim]<x[D*q+dim];});
            int l=create(s,m),r=create(m,e);
            nodes[id].left=l;nodes[id].right=r;
        }
        return id;
    }
    double limit(){
        for(int i=0;i<used;i++)values[i]=cand[i].d;
        nth_element(values.data(),values.data()+k-1,values.data()+used);
        const double r=sqrt(values[k-1])+1.e-10;
        return r*r;
    }
    void visit(int t,const double *z){
        const Node &b=nodes[t];
        if(b.left>=0){
            int l=b.left,r=b.right;
            double dl=nodes[l].bound(z),dr=nodes[r].bound(z);
            if(dl>dr){swap(l,r);swap(dl,dr);}
            if(dl<=cap)visit(l,z);
            if(dr<=cap)visit(r,z);
            return;
        }
        alignas(64) double dist[LEAF];
        int len=b.end-b.start;
        for(int i=0;i<len;i++){
            double d=0.;
            for(int j=0;j<D;j++){
                const double u=axes[j][b.start+i]-z[j];d+=u*u;
            }
            dist[i]=d;
        }
        for(int i=0;i<len;i++)if(dist[i]<=cap)cand[used++]={dist[i],order[b.start+i]};
        if(used>=next){
            cap=limit();
            int count=0;
            for(int i=0;i<used;i++)if(cand[i].d<=cap)cand[count++]=cand[i];
            used=count; next=used+max(k,128);
        }
    }
    bool predict(const double *z,double *out,double *nearest){
        used=0;next=k+max(32,k/4);cap=numeric_limits<double>::infinity();
        visit(0,z);
        if(used<k)return false;
        cap=limit();
        int count=0;
        double sum[3]={0.,0.,0.};
        double best=cap;
        for(int i=0;i<used;i++){
            const Entry e=cand[i];
            if(e.d<=cap){
                best=min(best,e.d);
                for(int j=0;j<3;j++)sum[j]+=y[3*e.i+j];
                count++;
            }
        }
        if(count<k)return false;
        for(int j=0;j<3;j++)out[j]=sum[j]/count;
        *nearest=sqrt(best);
        return true;
    }
};
extern "C" int lookup(int n,int m,int k,const double *x,const double *z,const double *y,
                      double *out,double *nearest){
    KD tree(n,k,x,y);
    for(int i=0;i<m;i++)if(!tree.predict(z+i*D,out+i*3,nearest+i))return 1;
    return 0;
}
"""

@functools.lru_cache(maxsize=1)
def compile_lookup():
    with tempfile.TemporaryDirectory() as tmp:
        target=Path(tmp)/'lookup.so'
        subprocess.run(['g++','-std=c++17','-O3','-march=native','-ffp-contract=off','-fPIC',
                        '-shared','-x','c++','-','-o',str(target)],input=_CPP,text=True,check=True)
        fn=ctypes.CDLL(str(target)).lookup
        fn.argtypes=[ctypes.c_int]*3+[np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')]*5
        fn.restype=ctypes.c_int
        return fn

def knn_scaled(x,z,y,k):
    """Return (predicted observations, closest Euclidean distances) on scaled data."""
    x,z,y=[np.ascontiguousarray(a,dtype=np.float64) for a in (x,z,y)]
    n,m=len(x),len(z)
    if not (1<=k<=n and x.shape==(n,5) and y.shape==(n,3) and z.shape==(m,5)):
        raise ValueError('Unexpected input size')
    if not all(np.isfinite(a).all() for a in (x,z,y)):
        raise ValueError('Nonfinite inputs')
    out=np.empty((m,3))
    distance=np.empty(m)
    if compile_lookup()(n,m,int(k),x,z,y,out,distance):
        raise ArithmeticError('Insufficient neighbours')
    return out,distance

def train_knn(x,z,y):
    sd=x.std(0)
    sd[sd<1.e-10]=1.
    k=min(len(x),512,max(15,int(np.ceil(.1*len(x)))))
    mu=x.mean(0)
    return knn_scaled((x-mu)/sd,(z-mu)/sd,y,k)[0]
