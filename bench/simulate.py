"""v6 integrator, unmodified. Output all transitions and reviews in integer ticks."""
from pathlib import Path
import os,sys,time,ctypes as c,numpy as np
from multiprocessing import Pool
os.chdir(Path(__file__).resolve().parent)
Path("raw").mkdir(exist_ok=True)
F=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')
solver=c.CDLL('./motion.so').evolve
solver.argtypes=[c.c_int]*3+[c.c_double]*3+[c.c_int]*2+[F]*4+[c.c_int,F,F]
solver.restype=c.c_int
def integrate(job):
 tag,n,s,dt,blocks,pol=job
 path=Path('raw')/f'{tag}_{n}_{s}_{pol}.npz'
 if path.exists() and os.getenv('FORCE','0')!='1': return
 rng=np.random.default_rng([39281,n,s])
 w=.018*rng.standard_normal(n);x=rng.uniform(-np.pi,np.pi,n)
 x=(np.diff(x)+np.pi)%(2*np.pi)-np.pi
 stride=round(20000/dt);step=blocks*stride
 out=np.empty((blocks,2));ev=np.empty((int(20*n*blocks/10+15000),14));sn=np.zeros(blocks*2*(n-1)+1)
 mode=4 if pol=='C' else 1
 factor=2 if pol=='H2' else 3
 m=solver(n-1,step,stride,dt,.25,128.,2000000000,mode,x,np.diff(w),out,ev,len(ev),np.array([.5,1.,0.,factor,.5]),sn)
 assert m>=0,(m,job)
 ev=ev[:m]
 d=ev[ev[:,2]==0]
 if pol=='C':assert len(d)==0
 else:assert np.all((abs(d[:,5])<np.pi/4)==(d[:,4]==1))
 assert out[:,1].sum()==(ev[:,2]==1).sum()
 with open(str(path)+'.tmp','wb') as fp:np.savez_compressed(fp,ev=ev[:,:5].astype(np.int32),x=d[:,5],out=out,dt=dt)
 os.replace(str(path)+'.tmp',path)
if __name__=='__main__':
 jobs=[('matched',n,s,.4,10,p) for n,m in [(1024,24),(2048,16),(4096,12),(8192,8),(16384,8)] for s in range(71000 if n==16384 else 61000,(71000 if n==16384 else 61000)+m) for p in ['C','H2']]
 with Pool(int(os.getenv('WORKERS','3'))) as pool:
    for i,_ in enumerate(pool.imap(integrate,jobs),1):print(i,'/',len(jobs),flush=True)
