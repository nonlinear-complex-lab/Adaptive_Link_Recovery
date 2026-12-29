"""Draw fresh initial conditions. Run exactly paired decision branches."""
from pathlib import Path
from multiprocessing import Pool
import os,ctypes as c,sys,time
import numpy as np
os.chdir(Path(__file__).resolve().parent)
F=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')
part=os.getenv("PART","raw")
name="paired" if part=="raw" else "bands"
solver=getattr(c.CDLL("./"+name+".so"),name)
solver.argtypes=[c.c_int,c.c_double,F,F,c.c_int,F,F]
solver.restype=c.c_int
def solve(job):
 n,label,dt=job
 t=time.monotonic()
 rng=np.random.default_rng([39281,n,label])
 w=.018*rng.standard_normal(n)
 x=rng.uniform(-np.pi,np.pi,n)
 x=(np.diff(x)+np.pi)%(2*np.pi)-np.pi
 summary=np.full(8,np.nan)
 rows=np.full((300,20 if part=="raw" else 32),np.nan)
 k=solver(n-1,dt,x,np.diff(w),len(rows),summary,rows)
 assert 0<=k<=len(rows)
 out=Path(part)/f"{n}_{label}_{dt}.npz"
 with open(str(out)+'.tmp','wb') as fp:
  np.savez_compressed(fp,summary=summary,rows=rows[:k])
 os.replace(str(out)+'.tmp',out)
 print(job, k,summary,round(time.monotonic()-t,3),flush=True)
if __name__=='__main__':
 Path(part).mkdir(exist_ok=True)
 jobs=[(n,s,.4) for s in range(277000,277032) for n in [64,128]]
 if len(sys.argv)>1: jobs=jobs[:int(sys.argv[1])]
 if len(sys.argv)>2:jobs=jobs[int(sys.argv[2]):]
 if os.getenv("SKIP","0")=="1":jobs=[j for j in jobs if not (Path(part)/("%s_%s_%s.npz"%j)).exists()]
 with Pool(int(os.getenv('WORKERS','3'))) as p:p.map(solve,jobs,chunksize=1)
