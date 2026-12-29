// Local feedback on paths, a three-arm junction and the same junction with a bypass.
// The graph enters the solver through an oriented edge list. No node accesses Q or N.
#include <cmath>
#include <algorithm>
#include <array>
#include <vector>
#include <cstdint>
#include <cassert>
using namespace std;
constexpr int N=64, M=64;
constexpr double pi=3.14159265358979323846, h=pi/2;
using ivec=array<int,M>;
using vec=array<double,M>;
struct Geometry{
 int m;
 ivec a{},b{},d{};int adj[M][4]{};
 struct Correction{int i,j,c;};
 vector<Correction> corr;
 Geometry(int ne,int* edges):m(ne) {
   for(int i=0;i<m;++i){a[i]=edges[2*i];b[i]=edges[2*i+1];}
   for(int i=0;i<m;++i)for(int j=0;j<m;++j)if(i!=j){
      int r=(b[i]==a[j])+(a[i]==b[j])-(a[i]==a[j])-(b[i]==b[j]);
      if(r){assert(d[i]<4);adj[i][d[i]++]=j;}
      // Start with the contiguous tridiagonal path operator, apply sparse corrections.
      int c=r-(abs(i-j)==1);if(c)corr.push_back({i,j,c});
   }
 }
 void update(vec& cor,const double* b)const{
   for(auto k:corr)cor[k.i]=0.;
   for(auto k:corr)cor[k.i]+=k.c*b[k.j];
 }
 void diffuse(vec& u)const{
   vec v;
   for(int i=0;i<m;++i){
     double t=(4-d[i])*u[i];
     for(int k=0;k<d[i];++k)t+=u[adj[i][k]];
     v[i]=.25*t;
   }
   for(int i=0;i<m;++i)u[i]=v[i];
 }
 int pairs(const vec& active)const{
   ivec f;for(int i=0;i<N;++i) f[i]=-1;
   auto find=[&](int i){while(f[i]>=0)i=f[i];return i;};
   for(int i=0;i<m;++i)if(active[i]){
     int u=find(a[i]),v=find(b[i]);
     if(u!=v){if(f[u]>f[v])swap(u,v);f[u]+=f[v];f[v]=u;}
   }
   int s=0;for(int i=0;i<N;++i)if(f[i]<0)s+=f[i]*f[i];return s;
 }
};

// Phase differences are reduced at each step. Evaluate sines with a polynomial on [-pi,pi].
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

extern "C" int evolve(int m,int* edges,double *initial,double *dw,double dt,int H,double phase,
                      double* D,int width,int* collect,double* output,double kernel){
 Geometry G(m,edges);
 auto torque=[=](double x){return sn(x)*(1.+kernel*dc(x));};
 int stride=lround(20000/dt),stop=10*stride,capsteps=lround(18000/dt),every=lround(40/dt);
 const double cap=1.-cos(.09),db=dt*.25/4500.,dg=dt*128/4500.;
 const int never=2000000000;
 vec x{},u{},v{},inc{},mul{},cor{},active{},hazard{},deadline{};
 mul.fill(1.);active.fill(1.);deadline.fill(1.);
 ivec natural{},born{},review{},send{},idx{};
 review.fill(never);
 double a0[M+2]{},a1[M+2]{},a2[M+2]{},a3[M+2]{};
 double * __restrict b=a0+1,* __restrict c=a1+1,* __restrict f=a2+1,* __restrict z=a3+1;
 int due=never,p=0,cut=0,nrev=0,nacc=0,ncap=0;
 bool refresh=false;
 long long pairs=N*N,total=0;
 for(int i=0;i<m;++i){x[i]=initial[i];b[i]=torque(x[i]);}
 for(int t=0;t<stop;++t){
   total+=pairs;
   if(refresh||t==due){
     due=never;
     for(int i=0;i<m;++i){
       if(f[i]>=0){send[i]=0;continue;}
       if(review[i]>t)due=min(due,review[i]);
       if(review[i]==t){
         nrev++;send[i]=fabs(x[i])<.5*h?1:-1;
         nacc+=send[i]==1;
       }
     }
     for(int i=0;i<m;++i){
       bool plus=false,minus=false;
       for(int k=0;k<G.d[i];++k){int cmd=send[G.adj[i][k]];plus|=cmd==1;minus|=cmd==-1;}
       inc[i]=plus?dg:0.; mul[i]=minus&&!plus?0.:1.;
     }
     refresh=false;
   }
   G.update(cor,b);
   #pragma omp simd
   for(int i=0;i<m;++i){
     double y=wrap(x[i]+.5*dt*(dw[i]+b[i+1]-2*b[i]+b[i-1]+cor[i]));
     c[i]=f[i]<0?0.:torque(y);
   }
   G.update(cor,c);
   int change=0;
   #pragma omp simd reduction(+:change)
   for(int i=0;i<m;++i){
     double y=wrap(x[i]+dt*(dw[i]+c[i+1]-2*c[i]+c[i-1]+cor[i]));
     x[i]=y;
     double d=dc(y),F=(2.*cap)/(cap+d)-1.,old=f[i];
     double q=max(0.,mul[i]*old+db*F+inc[i]*max(0.,F));
     // On the first interval after opening old = -1 and the new age is one tick.
     double d2=d*d;
     // A negative "phase" selects the specified constant hazard.
     double stepHazard=dt*(phase<0.?-phase:phase*d2*d2);
     hazard[i]+=old<0.?stepHazard:0.;
     bool close=hazard[i]>=deadline[i] || -old>=capsteps;
     double nf=old<0.?(close?0.:old-1.):(q>=1.?-1.:q);
     z[i]=nf;b[i]=nf<0.?0.:torque(y);
     change+=(nf<0)!=(old<0);
   }
   if(change){
     refresh=true;
     for(int i=0;i<m;++i)if((f[i]<0)!=(z[i]<0)){
        active[i]=z[i]>=0;
        if(z[i]<0){
          cut++;born[i]=t+1;
          natural[i]=inc[i]==0.;send[i]=-1;
          review[i]=H&&v[i]>1e-12?born[i]+max(1,int(round(2.*u[i]/v[i]/dt))):never;
          assert(idx[i]<width);deadline[i]=D[width*i+idx[i]++];hazard[i]=0.;
        }else{
          int age=t+1-born[i];ncap+=age==capsteps;
          if(natural[i]) {u[i]+=dt*age;v[i]+=1.;}
          if(born[i]>4*stride&&born[i]<=stop-capsteps){
             assert(p<100000);
             collect[p++]=age;
          }
        }
     }
     pairs=G.pairs(active);
   }
   swap(f,z);
   if((t+1)%every==0&&H){G.diffuse(u);G.diffuse(v);}
   if((t+1)%stride==0){
     *output++=double(total)/(N*N*stride);*output++=cut;
     *output++=nrev;*output++=nacc;*output++=ncap;
     total=0;cut=nrev=nacc=ncap=0;
   }
 }
 return p;
}

