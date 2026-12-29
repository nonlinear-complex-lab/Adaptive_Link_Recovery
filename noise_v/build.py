"""Generate the review filter from the same solver used for the graph transfer."""
from pathlib import Path
import os, sys, subprocess
root=Path(__file__).resolve().parent
scratch=Path(sys.argv[1]).resolve()
s=(root/'../net/graph.cpp').read_text().replace('N=64, M=64','N=64, M=67')
defs="""
// Local sensor and diagnostic records. One simulation at a time per worker.
struct Record {
  double threshold, stdev;
  int cursor,capacity;
  double *noise, *events;
  void reset(double th,double sd,int cap,double *r,double *out){
    threshold=th;stdev=sd;capacity=cap;cursor=0;noise=r;events=out;
  }
  double sample(double vel){
    assert(cursor<capacity);
    return vel+stdev*noise[cursor];
  }
  void log(int t,int i,double x,double vel,double w,bool disconnected,bool issued){
    double *ptr=events+cursor*7;
    ptr[0]=t;ptr[1]=i;ptr[2]=x;ptr[3]=vel;ptr[4]=w;
    ptr[5]=disconnected;ptr[6]=issued;
    ++cursor;
  }
} record;
extern "C" void reset(double th,double sd,int cap,double *z,double *out){
  record.reset(th,sd,cap,z,out);
}
extern "C" int records(){return record.cursor;}
"""
s=s.replace('struct Geometry{',defs+'\nstruct Geometry{')
pin='nrev++;send[i]=fabs(x[i])<.5*h?1:-1;'
assert s.count(pin)==1
s=s.replace(pin,'''nrev++;
         send[i]=-1;
         if(fabs(x[i])<.5*h){
           // The endpoint velocity difference uses the active state at review.
           assert(!active[i]);
           vec cc{};G.update(cc,b);
           double vel=dw[i]+b[i+1]-2*b[i]+b[i-1]+cc[i];
           double vi=dw[i];
           for(int k=0;k<G.d[i];++k){
             int j=G.adj[i][k];
             vi+=((G.b[i]==G.a[j])+(G.a[i]==G.b[j])-(G.a[i]==G.a[j])-(G.b[i]==G.b[j]))*b[j];
           }
           assert(fabs(vel-vi)<1.e-12);
           double measured=record.sample(vel);
           bool local_accept=fabs(measured)>record.threshold;
           // Only the oracle uses the graph label to choose its command.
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
           bool allowed=(H==1)||(H==2&&!detour)||(H==3&&local_accept);
           if(allowed)send[i]=1;
           record.log(t,i,x[i],vel,measured,!detour,allowed);
         }
''')
(scratch/'graph.cpp').write_text(s)
subprocess.run([sys.executable,root/'../net/speed.py'],cwd=scratch,check=True)
flags=os.getenv('CXXFLAGS','-Ofast -march=native -fopenmp-simd -mprefer-vector-width=512').split()
subprocess.run([os.getenv('CXX','g++'),*flags,'-std=c++17','-fPIC','-shared','fast.cpp','-o','fast.so'],cwd=scratch,check=True)
