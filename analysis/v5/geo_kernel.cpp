#include <cmath>
#include <algorithm>
#include <vector>
using namespace std;
template<int D> double dist(const double *a,const double *b){
 double s=0; for(int j=0;j<D;j++){double d=a[j]-b[j];s+=d*d;} return s;
}
// Columns 0:3 floral, 3:8 climate. Four panels: h1 records/observers, h0.5 records/observers
extern "C" void predict(int m,int n,const double* train,const double* query,
 const double* obs,const double* target,double* res){
 vector<double> e(m),t(m),z(4*m,0.),w(m);
 for(int j=0;j<n;j++){
  double de=1e300,dt=1e300;
  for(int i=0;i<m;i++){
   const double* a=train+8*i;const double* b=query+8*j;
   e[i]=dist<5>(a+3,b+3);t[i]=dist<3>(a,b);
   de=min(de,e[i]);dt=min(dt,t[i]);
  }
  for(int i=0;i<m;i++){e[i]=exp(-.5*(e[i]-de));t[i]=exp(-.5*(t[i]-dt));}
  for(int k=0;k<4;k++){
   double se=0,st=0,see=0,stt=0,hit=0;
   for(int i=0;i<m;i++){
    if(k==2){double a=e[i]*e[i],b=t[i]*t[i];e[i]=a*a;t[i]=b*b;}
    double wt=k%2?obs[i]:1./m;
    double a=e[i]*wt,b=t[i]*wt;
    w[i]=a;se+=a;st+=b;see+=a*a;stt+=b*b;hit+=a*t[i];
   }
   double* out=res+3*(n*k+j);
   out[1]=se*se/see;out[2]=st*st/stt;
   bool ok=out[1]>=20;
   out[0]=ok?hit/se:st;
   double b=k%2?target[j]:1./n;
   for(int i=0;i<m;i++)z[k*m+i]+=b*(ok?w[i]/se:(k%2?obs[i]:1./m));
  }
 }
 for(int j=0;j<n;j++){
  double dt=1e300;
  for(int i=0;i<m;i++){t[i]=dist<3>(train+8*i,query+8*j);dt=min(dt,t[i]);}
  double d[4]={};
  for(int i=0;i<m;i++){
   double a=exp(-.5*(t[i]-dt));double b=a*a;b*=b;
   d[0]+=a*z[i];d[1]+=a*z[m+i];d[2]+=b*z[2*m+i];d[3]+=b*z[3*m+i];
  }
  for(int k=0;k<4;k++){
   double* out=res+3*(n*k+j);
   out[0]=out[2]<20?1.:out[0]/d[k];
  }
 }
}
