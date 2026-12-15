#include <cmath>
#include <algorithm>
extern "C" void pairs(int n,const double* x,const double* y,const double* climate,double* out){
 double cuts[7]; int t=0;
 for(double k:{1.,10.,100.,900.,2000.,5000.,10000.}){double a=2*std::sin(k/(2*6371.0088)); cuts[t++]=a*a;}
 for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
  double ds=0,h[3];
  for(int k=0;k<3;k++){double v=x[i*3+k]-x[j*3+k];ds+=v*v;
    double u=y[i*3+k]-y[j*3+k];h[k]=.5*u*u;}
  int b=0;while(b<7 && ds>=cuts[b]) b++;
  auto add=[&](int a,int bin){double* p=out+40*a+4*bin;p[0]+=1;for(int k=0;k<3;k++)p[k+1]+=h[k];};
  add(i,b);add(j,b);
  if(b==4){
   double d=0;
   for(int k=0;k<5;k++){double v=climate[i*5+k]-climate[j*5+k];d+=v*v;}
   if(d<1 || d>=9){int s=d<1?8:9;add(i,s);add(j,s);}
  }
 }
}
