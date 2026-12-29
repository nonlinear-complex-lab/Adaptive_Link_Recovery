// Fallback experiment. Interventions only affect one open gap at one decision.
// Base law is the protected oscillator chain. Outcomes include the same prefix.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <vector>
#include <cstdio>
using namespace std;
constexpr int M = 144;
constexpr double pi=3.14159265358979323846, h=pi/2, cutoff=h/2;
struct Snapshot {
  alignas(64) double x[M]{},f[M]{},b[M]{};
  alignas(64) int cmd[M]{};
  long long score=0;
  int tick=0, site=0;
};
struct Outcome {
 long long score=0;
 int closed=-1, would=-1, neigh=0, reached=0;
 double phase=0;
#ifdef BAND
 int first=-1, firstsite=-1, firstclose=-1, multi=0, changes=0;
#endif
};
inline double sn(double x){
 double z=x*x;
 return x*(1.+z*(-1./6+z*(1./120+z*(-1./5040+z*(1./362880+z*(-1./39916800+z*(1./6227020800.+z*(-1./1307674368000.+z*(1./355687428096000.+z*(-1./121645100408832000.+z*(1./51090942171709440000.+z*(-1./25852016738884976640000.+z/15511210043330985984000000.))))))))))));
}
inline double dc(double x){
 double z=x*x;
 return z*(.5+z*(-1./24+z*(1./720+z*(-1./40320+z*(1./3628800+z*(-1./479001600.+z*(1./87178291200.+z*(-1./20922789888000.+z*(1./6402373705728000.+z*(-1./2432902008176640000.+z*(1./1124000727777607680000.-z/620448401733239439360000.)))))))))));
}
inline double wrap(double x){
 return (x>M_PI?x-2*M_PI:(x< -M_PI?x+2*M_PI:x));
}
// Replaying from a parent decision takes the current phase differences, fatigue,
// active torques, command states and prefix score. No new A commands are chosen
// after the focal decision. This makes clock updates unnecessary in replays.
static Outcome advance(const Snapshot& s,int n,double dt,const double* dw,
  int begin,int end,vector<Snapshot>* hist,int action,int deadline,int stop) {
 const double cap=1.-cos(.09),db=dt*.25/4500.,dg=dt*128./4500.;
 const int every=round(40./dt), never=2000000000;
 const int focus=s.site-1;
 alignas(64) double x[M]{}, f0[M]{}, z0[M]{}, b0[M]{}, c0[M]{}, mul[M]{}, inc[M]{};
 int sm[M]{}, birth[M]{}, ready[M]{};bool natural[M]{};
 double A[M]{},B[M]{},va[M]{},vb[M]{};
 int* send=sm+1;
 double * __restrict f=f0+1,* __restrict z=z0+1,* __restrict b=b0+1,* __restrict c=c0+1;
 long long score=s.score,q=0; int last=0;
 for(int i=0;i<n;++i){
    x[i]=s.x[i+1]; f[i]=s.f[i+1]; send[i]=s.cmd[i+1];
    b[i]=s.tick?s.b[i+1]:sn(x[i]);
    if(f[i]<0){q+=(i+1-last)*(i+1-last);last=i+1;}
 }
 q+=(n+1-last)*(n+1-last);
 if(focus>=0) {assert(f[focus]<0 && send[focus]==-1);send[focus]=action==2?1:-1;}
 bool refresh=true; int due=never;
 Outcome out;
 for(int t=s.tick;t<end;++t) {
  if(stop==t){
   assert(focus>=0 && send[focus]==1);
   send[focus]=-1;refresh=true;
  }
  if(refresh||due==t){
   due=never;
   if(hist) for(int i=0;i<n;++i) if(f[i]<0) {
    if(ready[i]>t)due=min(due,ready[i]);
    if(ready[i]==t && fabs(x[i])<cutoff){
      Snapshot ss;ss.score=score;ss.tick=t;ss.site=i+1;
      for(int j=0;j<n;++j){
       ss.x[j+1]=x[j];ss.f[j+1]=f[j];ss.cmd[j+1]=send[j];ss.b[j+1]=b[j];
      }
      hist->push_back(ss);send[i]=1;
    }
   }
   for(int i=0;i<n;++i){
     bool plus=send[i-1]==1 || send[i+1]==1;
     bool minus=send[i-1]==-1 || send[i+1]==-1;
     mul[i]=minus && !plus?0.:1.;inc[i]=plus?dg:0.;
   }
   refresh=false;
  }
  if(t>=begin)score+=q;
  #pragma omp simd
  for(int i=0;i<n;i++){
    double y=wrap(x[i]+.5*dt*(dw[i]+b[i+1]-2*b[i]+b[i-1]));
    c[i]=f[i]<0?0.:sn(y);
  }
  double change=0;
  #pragma omp simd reduction(+:change)
  for(int i=0;i<n;i++){
    double y=wrap(x[i]+dt*(dw[i]+c[i+1]-2*c[i]+c[i-1]));
    x[i]=y;
    double d=dc(y),F=(2.*cap)/(cap+d)-1.,old=f[i];
    double u=max(0.,mul[i]*old+db*F+inc[i]*max(0.,F));
    double newf=old<0.?(d>=1.?0.:old-1.):(u>=1.?-1.:u);
    z[i]=newf;b[i]=newf<0?0.:sn(y);
    change+=old<0.? (newf>=0.?1.:0.) : (newf<0.?1.:0.);
  }
  // Only the first focal closure is subject to the counterfactual deadline.
  if(focus>=0 && out.closed<0) {
   bool hit=z[focus]>=0;
   if(hit && out.would<0)out.would=t+1;
   bool close=deadline<0?hit:t+1==deadline;
   if(hit!=close){
    z[focus]=close?0.:f[focus]-1.;
    b[focus]=close?sn(x[focus]):0.;
    change+=close?1.:-1.;
   }
   if(close){out.closed=t+1;out.phase=x[focus];out.reached=hit;}
  }
  if(change) {
   int start=0;q=0;refresh=true;
   for(int i=0;i<n;i++){
    if((f[i]<0)!=(z[i]<0)){
#ifdef BAND
      ++out.changes;
      if(focus>=0 && abs(i-focus)==1 && (out.closed<0||t+1<=out.closed) && z[i]<0){
        if(out.first==-1){out.first=t+1;out.firstsite=i;}
        else if(out.first==t+1)out.multi=1;
      }
      if(out.firstsite==i && out.firstclose<0 && z[i]>=0)out.firstclose=t+1;
#endif
      if(z[i]<0) {
       send[i]=-1;
       if(focus>=0 && abs(i-focus)==1 && (out.closed<0||t+1<=out.closed))out.neigh++;
       if(hist){
        birth[i]=t+1;natural[i]=inc[i]==0.;
        ready[i]=B[i]>1.e-12?birth[i]+max(1.,round(2.*A[i]/B[i]/dt)):never;
       }
      }else{
       send[i]=0;
       if(hist&&natural[i]){A[i]+=dt*(t+1-birth[i]);B[i]+=1.;}
      }
    }
    if(z[i]<0){int len=i+1-start;q+=len*len;start=i+1;}
   }
   q+=(n+1-start)*(n+1-start);
  }
  swap(f,z);
  if(hist&&(t+1)%every==0){
   for(int i=0;i<n;i++){
    double l=i>0?.25:0.,r=i<n-1?.25:0.;
    va[i]=(1.-l-r)*A[i];vb[i]=(1.-l-r)*B[i];
    if(l){va[i]+=l*A[i-1];vb[i]+=l*B[i-1];}
    if(r){va[i]+=r*A[i+1];vb[i]+=r*B[i+1];}
   }
   for(int i=0;i<n;++i){A[i]=va[i];B[i]=vb[i];}
  }
 }
 out.score=score;
 return out;
}
extern "C" int paired(int n, double dt, double* x, double* dw,int cap,double* sum,double* rows){
 assert(n+2<M);
 const int end=llround(200000/dt),begin=llround(80000/dt);
 const double unit=100./((end-begin)*(n+1.)*(n+1.));
 vector<Snapshot> hist;
 Snapshot s;
 for(int i=1;i<=n;i++){s.x[i]=x[i-1];}
 auto parent=advance(s,n,dt,dw,begin,end,&hist,0,-1,-1);
 auto base=advance(s,n,dt,dw,begin,end,nullptr,0,-1,-1);
 int k=hist.size();assert(k<=cap);
 long long check=base.score,route=0,rest=0,dose=0;
 for(int j=0;j<k;++j){
   const Snapshot& h=hist[j];
   auto C=advance(h,n,dt,dw,begin,end,nullptr,1,-1,-1);
   auto A=advance(h,n,dt,dw,begin,end,nullptr,2,-1,-1);
   int deadline=C.closed==-1?end+1:C.closed;
   auto W=C.closed==A.closed ? A : advance(h,n,dt,dw,begin,end,nullptr,2,deadline,-1);
   auto L=(A.closed>=0 && A.closed<deadline)?advance(h,n,dt,dw,begin,end,nullptr,2,deadline,A.closed):W;
   assert(C.score==check);
   assert(W.closed==C.closed && L.closed==C.closed);
   check=A.score;
   route+=A.score-W.score; rest+=W.score-C.score; dose+=L.score-W.score;
   double* r=rows+20*j;
   r[0]=j+1;r[1]=h.tick;r[2]=h.site;r[3]=h.x[h.site];r[4]=C.score;r[5]=A.score;r[6]=W.score;r[7]=L.score;
   r[8]=C.closed;r[9]=A.closed;r[10]=W.closed;r[11]=W.would;r[12]=W.phase;
   r[13]=C.neigh;r[14]=A.neigh;r[15]=W.neigh;r[16]=L.neigh;r[17]=L.phase;
   r[18]=W.reached;r[19]=L.reached;
 }
 assert(check==parent.score);
 assert(route+rest==parent.score-base.score);
 sum[0]=parent.score;sum[1]=base.score;sum[2]=k;sum[3]=route*unit;sum[4]=rest*unit;sum[5]=dose*unit;sum[6]=(parent.score-base.score)*unit;sum[7]=unit;
 return k;
}
