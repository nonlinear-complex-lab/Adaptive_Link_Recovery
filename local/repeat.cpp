#include <cmath>
#include <algorithm>
using namespace std;
struct State{
 double x,y,f;
 State operator+(State v)const{return {x+v.x,y+v.y,f+v.f};}
 State operator*(double a)const{return {x*a,y*a,f*a};}
};
extern "C" void repeat(int a,int b,int c,double u,double v,double x,double y,double T,double dt,double h,double*out) {
 bool on=false, healed=false;
 double t=0, loss=0, A=T, B=T,count=1;
 State z={x,y,0};
 auto f=[&](State p){
  double j=on?sin(p.x):0,k=healed?sin(p.y):0,d=cos(p.x);
  return State{u-j/a-(j+k)/b,v-k/c-(j+k)/b,(on&&!healed?128.25/4500*max(0.,(d-cos(.09))/(2.-cos(.09)-d)):0.)};
 };
 auto step=[&](double d){
  State a=f(z),b=f(z+a*(d/2)),c=f(z+b*(d/2)),e=f(z+c*d);
  return z+(a+b*2+c*2+e)*(d/6);
 };
 auto event=[&](State w){return (!healed&&abs(w.y)>=h)||(!on&&abs(w.x)>=h)||(on&&w.f>=1);};
 while(t<T && !(healed&&on)){
  double d=min(dt,T-t);
  State next=step(d);
  const double val=(!on)*a*b+(!healed)*b*c+(!(on&&healed))*a*c;
  if(event(next)){
   double lo=0,hi=d;
   for(int j=0;j<32;j++){double m=.5*(lo+hi);if(event(step(m)))hi=m;else lo=m;}
   d=hi;next=step(d);
   if(!healed&&abs(next.y)>=h-1e-12){healed=true;A=t+d;}
   if(!on&&abs(next.x)>=h-1e-12){on=true;next.f=0;if(healed)B=t+d;}
   else if(on&&next.f>=1-1e-12){on=false;next.f=0;count++;}
  }
  loss+=d*val;t+=d;z=next;
 }
 out[0]=2*((a+b)*c*T-loss)/((a+b+c)*(a+b+c)*T);out[1]=A;out[2]=B;out[3]=count;
}
