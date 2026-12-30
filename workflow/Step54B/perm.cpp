#include <vector>
#include <tuple>
#include <algorithm>
#include <cmath>
using namespace std;
extern "C" void compare(int n,int m,int B,double*x,double*y,double*z,double*out){
 vector<pair<int,int>> links;
 for(int i=0,j=0;i<n;i++){
  while(j<m && y[2*j]<x[i]-max(.002,x[i]*.00001001))j++;
  for(int l=j;l<m;l++){
   double d=y[2*l]-x[i],w=max(.002,(y[2*l]+x[i])*.000005);
   if(d>w)break;
   if(abs(d)<=w)links.emplace_back(i,l);
  }
 }
 if(links.size()<6)return;
 vector<double> r(m); vector<tuple<double,int,int>> h(links.size());
 vector<char> a(n),b(m);
 for(int w=0;w<2;w++){
  double norm=0;
  for(int j=0;j<m;j++){r[j]=w?y[2*j]*y[2*j]*sqrt(y[2*j+1]):y[2*j+1];norm+=r[j]*r[j];}
  for(int t=0;t<B;t++){
   double *v=z+(B*w+t)*n;
   int id=0;for(auto [i,j]:links)h[id++]=make_tuple(v[i]*r[j],i,j);
   sort(h.rbegin(),h.rend());fill(a.begin(),a.end(),0);fill(b.begin(),b.end(),0);
   int p=0;double dot=0;
   for(auto [d,i,j]:h)if(!a[i]&&!b[j]){a[i]=b[j]=1;p++;dot+=d;}
   if(p>=6)out[t]=max(out[t],dot/sqrt(norm));
  }
 }
}
