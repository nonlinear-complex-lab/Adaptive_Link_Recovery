"""Instrument the reference solver for up to three retries with sensor noise."""
from pathlib import Path
import os,sys,subprocess
root=Path(__file__).resolve().parent
scratch=Path(sys.argv[1]).resolve()
s=(root/'../net/graph.cpp').read_text().replace('N=64, M=64','N=64, M=67')
s=s.replace('auto torque=[=](double x){return sn(x)*(1.+kernel*dc(x));};','auto torque=[=](double x){return sn(x);};')
defs="""
// The decision has access to two local measurements. Connectivity is only for O and diagnostics.
struct Record {
  double threshold, stdev;
  int cursor,capacity;
  double *noise, *events;
  void reset(double th,double sd,int cap,double *r,double *out){
    threshold=th;stdev=sd;capacity=cap;cursor=0;noise=r;events=out;
  }
  double sample(double vel,int offset){
    assert(cursor<capacity);
    return vel+stdev*noise[2*cursor+offset];
  }
  void log(int t,int i,double x,double vel,double old,double w,double z,int age,int retry,bool disconnected,bool issued){
    double *ptr=events+cursor*11;
    ptr[0]=t;ptr[1]=i;ptr[2]=x;ptr[3]=vel;ptr[4]=old;ptr[5]=w;ptr[6]=z;
    ptr[7]=age;ptr[8]=disconnected;ptr[9]=issued;ptr[10]=retry;
    ++cursor;
  }
} record;
extern "C" void reset(double th,double sd,int cap,double *z,double *out){
  record.reset(th,sd,cap,z,out);
}
extern "C" int records(){return record.cursor;}
"""
s=s.replace('struct Geometry{',defs+'\nstruct Geometry{').replace('long long pairs=N*N,total=0;', 'long long pairs=N*N,total=0;vec past{},stored{};ivec measured{},retry{};')
pin='if(review[i]==t){\n         nrev++;send[i]=fabs(x[i])<.5*h?1:-1;'
assert s.count(pin)==1
s=s.replace(pin,'''if(review[i]!=never && review[i]-100>t)due=min(due,review[i]-100);
       if(review[i]-t==100 || review[i]==t){
         assert(!active[i]);
         double vel=dw[i];
         for(int k=0;k<G.d[i];++k){
           int j=G.adj[i][k];
           vel+=((G.b[i]==G.a[j])+(G.a[i]==G.b[j])-(G.a[i]==G.a[j])-(G.b[i]==G.b[j]))*b[j];
         }
         vec cc{};G.update(cc,b);
         assert(fabs(vel-(dw[i]+b[i+1]-2*b[i]+b[i-1]+cc[i]))<1.e-12);
         if(review[i]-t==100){
           past[i]=vel;measured[i]=t;continue;
         }
         ++nrev;
         send[i]=-1;
         if(fabs(x[i])<.5*h){
           int age=t-born[i];
           if(age>=100)assert(measured[i]==t-100);
           double old=age>=100?past[i]:0.;
           double now=record.sample(vel,0);
           double prev=retry[i]>0?stored[i]:(age>=100?record.sample(old,1):0.);
           bool accept=age>=100&&fabs(now)>record.threshold&&fabs(now-prev)<=.1*fabs(now);
           bool detour=i<64;
           if(detour)for(int j=i/16*16;j<i/16*16+16;++j)if(j!=i&&!active[j])detour=false;
           bool seen[N]{};seen[G.a[i]]=true;
           for(int k=0;k<N;++k){
             bool changed=false;
             for(int j=0;j<m;++j)if(active[j]&&seen[G.a[j]]!=seen[G.b[j]]){
                 seen[G.a[j]]=seen[G.b[j]]=true; changed=true;
             }
             if(!changed)break;
           }
           assert(detour==seen[G.b[i]]);
           assert(H>0&&H<=3);
           bool allowed=(H==1)||(H==2&&!detour)||(H==3&&accept);
           if(allowed)send[i]=1;
           record.log(t,i,x[i],vel,old,now,prev,age,retry[i],!detour,allowed);
           if(H==3&&!allowed&&retry[i]<3){
             past[i]=vel;measured[i]=t;stored[i]=now;
             ++retry[i];review[i]=t+100;due=min(due,t+100);
           }
         }
''')
s=s.replace('cut++;born[i]=t+1;', 'cut++;born[i]=t+1;retry[i]=0;')
(scratch/'graph.cpp').write_text(s)
subprocess.run([sys.executable,root/'../net/speed.py'],cwd=scratch,check=True)
flags=os.getenv('CXXFLAGS','-Ofast -march=native -fopenmp-simd -mprefer-vector-width=512').split()
subprocess.run([os.getenv('CXX','g++'),*flags,'-std=c++17','-fPIC','-shared','fast.cpp','-o','fast.so'],cwd=scratch,check=True)
