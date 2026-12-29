"""Follow-up odd torque and temporal-resolution checks on the paired labels."""
import numpy as np
import os,time
from multiprocessing import Pool
os.environ["NET_SPECIALIZED"]="1"
from integrate import run
from produce import save,graphs
def task(job):
    k,s,lam,tag=job
    p=np.loadtxt('duration_'+k+'.csv',skiprows=1,delimiter=',',dtype=np.int32)[:,1]
    if tag=='odd_' or tag=='validation_':dt=.4;kernel=(-.25 if tag=="odd_" else 0.)
    if tag=='fine_':dt=.2;kernel=0.;p=2*p
    return [(k,s,'H' if h else 'C',lam,run(k,s,h,lam,p,dt,kernel)[0]) for h in [0,1]]
if __name__=='__main__':
    t=time.time()
    with Pool(int(os.getenv("WORKERS",3))) as pool:
        for tag,n,laws in [('validation_',64,(0,1)),('odd_',24,(0,1,-1)),('fine_',8,(0,1))]:
            jobs=[(k,(761000 if tag=="validation_" else 661000)+1000*i+j,lam,tag) for j in range(n) for lam in laws for i,k in enumerate(graphs)]
            records=[]
            for r in pool.imap(task,jobs):
                records.extend(r)
                if len(records)%(6*len(laws))==0:
                    print(tag,len(records),round(time.time()-t,1),flush=True)
            save(records,tag)

