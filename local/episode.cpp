#include <cmath>
#include <algorithm>
#include <cassert>
using namespace std;
const int L=20;
const double h=M_PI/2;
double da(double x){return abs(remainder(x,2*M_PI));}
extern "C" double integrate(int a,int b,int c,int ne,const int*E,double K,const double*om,const double*ini,double T,double dt,int release,double*out){
 int n=a+b+c;assert(n<=L);
 double z[L],k1[L],k2[L],k3[L],k4[L],temp[L],end[L];
 copy(ini,ini+n,z);bool left=!release,right=false;
 auto f=[&](const double* x,double*v){
  copy(om,om+n,v);
  for(int i=0;i<ne;i++){
   int j=E[2*i],k=E[2*i+1]; double t=K*sin(x[k]-x[j]);v[j]+=t;v[k]-=t;
  }
  if(left){double t=sin(x[a]-x[0]);v[0]+=t;v[a]-=t;}
  if(right){double t=sin(x[a]-x[a+b]);v[a+b]+=t;v[a]-=t;}
 };
 auto step=[&](double d){
  f(z,k1);
  for(int j=0;j<n;j++)temp[j]=z[j]+.5*d*k1[j];
  f(temp,k2);
  for(int j=0;j<n;j++)temp[j]=z[j]+.5*d*k2[j];
  f(temp,k3);
  for(int j=0;j<n;j++)temp[j]=z[j]+d*k3[j];
  f(temp,k4);
  for(int j=0;j<n;j++)end[j]=z[j]+d/6*(k1[j]+2*k2[j]+2*k3[j]+k4[j]);
 };
 out[0]=T;out[1]=release?T:0.;
 double t=0,loss=0;
 auto cross=[&](){return (!left&&da(end[a]-end[0])>=h)||(!right&&da(end[a]-end[a+b])>=h);};
 while(t<T&&!(left&&right)){
   double d=min(T-t,dt);step(d);
   int pairs=(!left)*a*b+(!right)*b*c+(!(left&&right))*a*c;
   if(cross()){
    double lo=0,hi=d;
    for(int j=0;j<32;j++){double mid=.5*(lo+hi);step(mid);if(cross())hi=mid;else lo=mid;}
    d=hi; step(d);
    if(!left&&da(end[a]-end[0])>=h-1e-12){out[1]=t+d;left=true;}
    if(!right&&da(end[a]-end[a+b])>=h-1e-12){out[0]=t+d;right=true;}
   }
   loss+=d*pairs;
   copy(end,end+n,z);t+=d;
 }
 return 1-2*loss/(T*n*n);
}

