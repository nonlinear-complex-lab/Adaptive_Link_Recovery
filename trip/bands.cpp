// Additional prefix checks and age-localized effects using the SAME branch law.
// End simulations at min(t_j + P, 200000).
#define BAND
#include "paired.cpp"
extern "C" int bands(int n,double dt,double* x,double* dw,int cap,double* sum,double* rows) {
 const int end=llround(200000/dt),begin=llround(80000/dt),P=llround(18000/dt);
 vector<Snapshot> hist;Snapshot s;
 for(int i=1;i<=n;i++)s.x[i]=x[i-1];
 auto par=advance(s,n,dt,dw,begin,end,&hist,0,-1,-1);
 sum[0]=par.score;
 int k=hist.size();assert(k<=cap);
 for(int j=0;j<k;++j){
  Snapshot h=hist[j];h.score=0;
  int top=min(h.tick+P,end);
  double* r=rows+32*j;
  r[0]=j+1;r[1]=h.tick;r[2]=h.site;r[3]=h.x[h.site];
  for(int clip=0;clip<2;clip++){
    int b=clip?max(begin,h.tick):h.tick;
    if(clip&&b>=top){for(int i=0;i<4;i++)r[8+i]=0.;continue;}
    if(clip&&b==h.tick){for(int i=0;i<4;i++)r[8+i]=r[4+i];continue;}
    auto C=advance(h,n,dt,dw,b,top,nullptr,1,-1,-1);
    auto A=advance(h,n,dt,dw,b,top,nullptr,2,-1,-1);
    int deadline=C.closed==-1?end+1:C.closed;
    auto W=C.closed==A.closed ? A : advance(h,n,dt,dw,b,top,nullptr,2,deadline,-1);
    auto L=(A.closed>=0 && A.closed<deadline)?advance(h,n,dt,dw,b,top,nullptr,2,deadline,A.closed):W;
    assert(W.closed==C.closed && L.closed==C.closed);
    double* q=r+4+4*clip;
    q[0]=C.score;q[1]=A.score;q[2]=W.score;q[3]=L.score;
    if(clip==0){
     r[12]=C.closed;r[13]=A.closed;r[14]=W.closed;r[15]=W.would;
     r[16]=C.neigh;r[17]=A.neigh;r[18]=W.neigh;r[19]=L.neigh;
     r[20]=A.first;r[21]=A.firstsite+1;r[22]=A.firstclose;r[23]=A.multi;
     r[24]=C.changes;r[25]=A.changes;r[26]=W.changes;r[27]=L.changes;
     // Reversed control. Retain C but impose the A source deadline.
     auto Z=C.closed==A.closed ? C : advance(h,n,dt,dw,b,top,nullptr,1,A.closed<0?end+1:A.closed,-1);
     assert(Z.closed==A.closed);
     r[28]=Z.score;r[29]=Z.changes;r[30]=Z.phase;r[31]=Z.reached;
    }
  }
 }
 return k;
}
