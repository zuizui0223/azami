#include <cmath>
extern "C" void covariance(int n,int m,const double *x,const double *v,double *out){
 const double limit=1000./6371.;
 for(int i=0;i<n;i++){
   const double *a=x+3*i;
   for(int j=0;j<=i;j++){
     const double *b=x+3*j;
     double dx=a[0]-b[0];
     if(dx>limit)continue; // lexicographically sorted unit vectors
     double dy=a[1]-b[1],dz=a[2]-b[2];
     double q=dx*dx+dy*dy+dz*dz;
     if(q>=limit*limit)continue;
     double r=std::sqrt(q)/limit;
     for(int h=0;h<2;h++){
       double t=r*(2-h);
       if(t>=1.) continue;
       double s=(1-t)*(1-t),w=s*s*(1+4*t)*(i==j?1:2);
       for(int k=0;k<m;k++)out[h*m+k]+=w*v[i*m+k]*v[j*m+k];
     }
   }
 }
}
