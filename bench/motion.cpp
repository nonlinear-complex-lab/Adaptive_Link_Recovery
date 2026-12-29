#include <cmath>
#include <algorithm>
#include <vector>
using namespace std;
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
/* 'n' is edge count. Age of an OFF edge after k additional steps is -(k+1).
   Activation is decided at the start of an interval, fatigue samples the end phase.
   Event k records the state change at k*dt after k phase intervals. */
extern "C" int evolve(int n,int steps,int stride,double dt,double beta,double gain,int wait,int mode, double *d0,double *dw,double *out,double* events,int limit,double* pars,double* snapshot){
  const double cap=1.-cos(.09),N=n+1, invN2=1./(N*N),db=dt*beta/4500.,dg=dt*gain/4500.;
  vector<double> x0(d0,d0+n),f0(n+2),z0(n+2),b0(n+2),c0(n+2),act(n),cosx(n);
  double * __restrict x=x0.data(), * __restrict f=f0.data()+1, * __restrict z=z0.data()+1, * __restrict b=b0.data()+1,* __restrict c=c0.data()+1;
  // mode 0 = shared occupation, 1 = half, 2 = learned-wait clamp,
  // 3 = learned-wait acceleration, 4 = no action, 5 = time-weighted occupation.
  // 6 = private duration and occupation, 7 = shared duration, private occupation.
  // 8 = retained absolute pi/4, independently of closure angle.
  // Extra controls. pre=1 holds a clamp from opening until review.
  // pre=2 clears active neighboring fatigue just once on an A decision.
  const int pre=pars[1], fixed=pars[2];
  const double factor=pars[3],frac=pars[4];
  const int every=round(40./dt);
  const bool shared=mode!=6,learn=mode!=4;
  const double h=pars[0]*M_PI, off=pars[0]==.5 ? 1.:1.-cos(h);
  vector<double>C(n),vc(n),integ(n),gb(n),gc(n);
  double * __restrict acc=integ.data();
  const int never=2000000000;
  vector<double>A(n),B(n),va(n),vb(n),inc(n),mul(n,1.);
  vector<int> natural(n), born(n), waits(n,never), broadcast(n+2),opposing(n);
  int *send=broadcast.data()+1;
  int p=0, due=never, conflicts=0, cut=0;
  bool refresh=false;
  double q=1.,qsum=0.;
  for(int i=0;i<n;i++) b[i]=sn(x[i]);
  for(int t=0;t<steps;t++){
    qsum+=q;
    if(refresh || due==t){
      due=never;
      for(int i=0;i<n;i++){
        if(f[i]>=0){send[i]=0;continue;}
        if(waits[i]==never)continue;
        const int ready=born[i]+waits[i];
        if(ready>t) due=min(due,ready);
        if(ready==t){
          if(send[i]>0)return -3;
          // C/B is the mean of the observed episode-mean phase distances.
          const double den=(mode==5?A[i]:(mode==7?gb[i]:B[i]));
          const double th=den>1.e-12?(mode==7?gc[i]:C[i])/den:0.;
          if(mode==0 && den<=1.e-12)return -4;
          bool pos=fabs(x[i])<th;
          if(mode==1 || mode==9) pos=fabs(x[i])<frac*h;
          if(mode==2) pos=false;
          if(mode==3) pos=true;
          if(mode==8) pos=fabs(x[i])<M_PI/4;
          send[i]=pos?1:(mode==9?0:-1);
          if(pre==2 && pos){
            for(int j:{i-1,i+1}) if(j>=0 && j<n && f[j]>=0) f[j]=0.;
          }
          if(p>=limit)return -1;
          double *e=events+14*p++;
          e[0]=t;e[1]=i+1;e[2]=0;e[3]=waits[i];e[4]=send[i];
          e[5]=x[i];e[6]=th;e[7]=A[i];e[8]=B[i];e[9]=C[i];
          e[10]=gb[i];e[11]=gc[i];e[12]=den;e[13]=0.;
        }
      }
      for(int i=0;i<n;i++){
        bool plus=send[i-1]==1 || send[i+1]==1;
        bool minus=send[i-1]==-1 || send[i+1]==-1;
        if(t>=4*stride && minus && plus && !opposing[i])conflicts++;
        opposing[i]=minus && plus;
        mul[i]=minus && !plus?0.:1.;
        inc[i]=plus?dg:0.;
      }
      refresh=false;
    }
    #pragma omp simd
    for(int i=0;i<n;i++){
       double y=wrap(x[i]+.5*dt*(dw[i]+b[i+1]-2*b[i]+b[i-1]));
       c[i]=f[i]<0?0.:sn(y);
    }
    double change=0;
    #pragma omp simd reduction(+:change)
    for(int i=0;i<n;i++){
       double y=wrap(x[i]+dt*(dw[i]+c[i+1]-2*c[i]+c[i-1]));
       // Composite trapezoid over the entire observed gap, including the endpoint.
       acc[i]+=(f[i]<0?.5*(fabs(x[i])+fabs(y)):0.);
       x[i]=y;
       double d=dc(y),F=(2.*cap)/(cap+d)-1.,old=f[i];
       double u=max(0.,mul[i]*old+db*F+inc[i]*max(0.,F));
       double newf=old<0.?(d>=off?0.:old-1.):(u>=1.?-1.:u);
       z[i]=newf; b[i]=newf<0?0.:sn(y);
       change+=old<0.? (newf>=0.?1.:0.) : (newf<0.?1.:0.);
    }
    if(change){
      int start=0;double qq=0;refresh=true;
      for(int i=0;i<n;i++){
        if((f[i]<0)!=(z[i]<0)){
          if(p>=limit)return -1;
          bool opening=z[i]<0;
          if(opening){
             cut++;
             born[i]=t+1;send[i]=(pre==1?-1:0);
             natural[i]=inc[i]==0.;
             if(fixed>0)waits[i]=round(fixed/dt);
             else if(learn)waits[i]=B[i]>1e-12?max(1.,round(factor*A[i]/B[i]/dt)):never;
             else waits[i]=mode==5?never:wait;
          }
          double *e=events+14*p++;
          e[0]=t+1;e[1]=i+1;e[2]=opening?1:-1;e[3]=waits[i];e[4]=natural[i];
          e[5]=x[i];e[6]=t+1-born[i];e[7]=A[i];e[8]=B[i];e[9]=send[i];
          e[10]=inc[i]>0.;e[11]=mul[i]==0.;
          e[12]=C[i];e[13]=opening?0.:acc[i]/(t+1-born[i]);
          if(!opening && learn && natural[i]){
             A[i]+=dt*(t+1-born[i]);B[i]+=1.;
             C[i]+=mode==5?dt*acc[i]:e[13];
             gb[i]+=1.; gc[i]+=e[13];
          }
          acc[i]=0.;
        }
        if(z[i]<0){int len=i+1-start;qq+=len*len;start=i+1;}
      }
      qq+=(N-start)*(N-start);q=qq*invN2;
    }
    swap(f,z);
    if(shared && (t+1)%every==0){
      for(int i=0;i<n;i++){
        double l=i>0?.25:0.,r=i<n-1?.25:0.;
        vc[i]=(1.-l-r)*C[i]; if(l)vc[i]+=l*C[i-1]; if(r)vc[i]+=r*C[i+1];
        va[i]=(1.-l-r)*A[i];vb[i]=(1.-l-r)*B[i];
        if(l){va[i]+=l*A[i-1];vb[i]+=l*B[i-1];}
        if(r){va[i]+=r*A[i+1];vb[i]+=r*B[i+1];}
      }
      C.swap(vc); A.swap(va); B.swap(vb);
    }
    if((t+1)%stride==0){
        // Read-only reporting at block boundaries.
        for(int i=0;i<n;i++){
          double den=(mode==5?A[i]:(mode==7?gb[i]:B[i]));
          *snapshot++=den>1.e-12?(mode==7?gc[i]:C[i])/den:-1;
          *snapshot++=B[i]>1.e-12?3*A[i]/B[i]:-1;
        }
        *out++=qsum/stride;*out++=cut;cut=0;qsum=0;
    }
  }
  snapshot[0]=conflicts;
  return p;
}
