#include <cmath>
#include <vector>
#include <algorithm>
#include <numeric>
#include <cstdint>
// All arrays C-contiguous. The multiplier matrix is block by replicate.
extern "C" void evaluate(int n,int R,const double* y,const double* q,const int32_t* block,
 const double* mult,const double* target,double* out){
 std::vector<double> z(R),c(R);
 std::vector<int> order(n);
 std::iota(order.begin(),order.end(),0);
 for(int i=0;i<n;i++){
  auto p=mult+block[i]*R;
  for(int j=0;j<R;j++) z[j]+=q[i]*p[j];
 }
 for(int a=0;a<3;a++){
  std::sort(order.begin(),order.end(),[&](int l,int r){return y[3*l+a]<y[3*r+a];});
  std::fill(c.begin(),c.end(),0.);
  auto loss=out+a*R;
  for(int i:order){
   auto p=mult+block[i]*R;
   double x=y[3*i+a]-target[a], v=std::abs(x)+x, d=q[i];
   for(int j=0;j<R;j++){
    double w=d*p[j];
    loss[j]+=w*(v*z[j]-x*(2*c[j]+w));
    c[j]+=w;
   }
  }
  for(int j=0;j<R;j++) loss[j]/=z[j]*z[j];
 }
}
