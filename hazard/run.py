import os
from multiprocessing import Pool
from pathlib import Path
import ctypes as c
import numpy as np
import csv
os.chdir(Path(__file__).resolve().parent)
I,D=c.c_int,c.c_double
ip,fp=[np.ctypeslib.ndpointer(dtype=t,flags="C_CONTIGUOUS") for t in [np.int32,np.float64]]
solver=c.CDLL("./hazard.so").evolve
solver.argtypes=[I,ip,fp,fp,D,I,D,fp,I,ip,fp,D]
def simulate(job):
 label,law,H=job
 rng=np.random.default_rng([39281,64,label])
 w=.018*rng.standard_normal(64);phi=rng.uniform(-np.pi,np.pi,64)
 x=(np.diff(phi)+np.pi)%(2*np.pi)-np.pi
 edges=np.column_stack((np.arange(63),np.arange(1,64))).astype(np.int32)
 E=np.random.default_rng([583091,label]).standard_exponential((63,1024))
 rate={'constant':-.01,'phase':.01,'slow':-1/1200}[law]
 blocks=np.empty((10,5)); length=np.empty(100000,np.int32)
 p=solver(63,edges,x,np.diff(w),.4,H,rate,E,1024,length,blocks,0.)
 assert 0<=p<=100000 and np.all((blocks[:,0]>=1/64)&(blocks[:,0]<=1))
 return [[label,law,H,i+1,*b] for i,b in enumerate(blocks)]
if __name__=='__main__':
 jobs=[(s,l,p) for l in ['phase','constant','slow'] for s in range(389000,389032) for p in [0,1]]
 with Pool(int(os.getenv('WORKERS','3'))) as pool,open('blocks.csv','w') as f:
  w=csv.writer(f)
  w.writerow('label law H block Q openings reviews accelerations capped'.split())
  for r in pool.imap(simulate,jobs,chunksize=1):w.writerows(r);f.flush()
