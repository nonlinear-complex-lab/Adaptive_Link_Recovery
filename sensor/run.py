from pathlib import Path
from multiprocessing import Pool
from topology import start
import ctypes as ct,os,sys,time,csv,numpy as np
os.chdir(Path(__file__).resolve().parent)
I,D=ct.c_int,ct.c_double
ip,fp=[np.ctypeslib.ndpointer(dtype=t,flags="C_CONTIGUOUS") for t in [np.int32,np.float64]]
solvers={}
pol={'C':(0,0),'H':(1,0),'O':(2,0),'S':(3,1e-5),'low':(3,1e-6),'high':(3,1e-4),'rand':(5,0)}
def simulate(job):
 kind,label,name,code,p=job
 e,x,dw=start(kind,label);m=len(e);n=int(e.max()+1);width=8000
 if n not in solvers:
    solver=ct.CDLL('./s%d.so'%n).evolve
    solver.argtypes=[I,ip,fp,fp,D,I,D,ip,I,ip,fp,D]
    solvers[n]=solver
 D0=np.zeros(2*m+width,np.int32)
 if kind=='bypass':
    for i in list(range(42))+[63]:D0[2*i+1]=-1
 elif kind!='path':
    first=0
    for i,(a,b) in enumerate(e):
        if b<a:
            D0[2*first:2*(i+1)].reshape(-1,2)[:]=[first,i+1-first];first=i+1
    assert first==n
 if code==5:
    D0[2*m:]=(np.random.default_rng([8643705,label]).integers(0,1023,size=width)<183)
 out=np.zeros(50+9*width);buf=np.zeros(100000,np.int32)
 k=solvers[n](m,e,x,dw,.4,code,1.,D0,width,buf,out,p)
 assert 0<=k<width
 b=out[:50].reshape(10,5);data=out[50:50+9*k].reshape(k,9)
 assert b[:,2].sum()==k and b[:,3].sum()==data[:,6].sum()
 return job[:3],b,data
def batch(tag, jobs):
 t=time.monotonic()
 with Pool(int(os.getenv('WORKERS','5'))) as pool,open(tag+'_blocks.csv','w') as a,open(tag+'_reviews.csv','w') as f:
    u,w=csv.writer(a),csv.writer(f)
    u.writerow('graph seed pol block Q cuts reviews actions caps'.split())
    w.writerow('graph seed pol tick edge x v sep eligible act age pairs'.split())
    for i,(meta,b,data) in enumerate(pool.imap(simulate,jobs,chunksize=2)):
        u.writerows([(*meta,j+1,*row) for j,row in enumerate(b)])
        w.writerows([(*meta,*row) for row in data])
        if (i+1)%128==0 or i+1==len(jobs):print(tag,i+1,len(jobs),round(time.monotonic()-t,1),flush=True)
def setup(kind,start,count,actions):
 return [(kind,k,a,*pol[a]) for k in range(start,start+count) for a in actions.split()]
if __name__=='__main__':
 for opt in sys.argv[1:]:
    if opt=='audit':batch(opt,setup('four',871000,96,'H O'))
    elif opt=='primary':batch(opt,setup('four',930000,192,'C H O S low high rand'))
    elif opt=='transfer':
        jobs=[]
        for g,k in [('three',931000),('bypass',932000),('path',933000),('long',935000),('eight',936000)]:jobs+=setup(g,k,64,'C H O S')
        batch(opt,jobs)
    elif opt=='dry':batch('dry',setup('four',871000,4,'C H O S'))
    else:raise ValueError(opt)
