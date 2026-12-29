"""Fresh interior validation using the same independent draws as the new endpoints.
Initial grid used 24 other seeds per graph for discovery. Conditional on training pools.
"""
import csv,os,time
os.environ['NET_SPECIALIZED']='1'
from multiprocessing import Pool
import numpy as np
from produce import save,graphs,task
from pathlib import Path
def endpoints():
    from collections import defaultdict
    kept=defaultdict(list)
    with open('validation_blocks.csv') as f:
        for row in list(csv.reader(f))[1:]:
            k,s,h,lam,j=row[:5]
            key=(k,int(s),h,int(float(lam)))
            assert int(j)==len(kept[key])+1
            kept[key].append(list(map(float,row[5:])))
    assert len(kept)==768 and all(len(b)==10 for b in kept.values())
    return [(*z,np.array(q)) for z,q in kept.items()]
if __name__=='__main__':
    t=time.time()
    rows=endpoints()
    with Pool(int(os.getenv('WORKERS',3))) as pool:
        jobs=[(k,761000+1000*i+j,lam) for j in range(64) for lam in (.25,.3125,.375,.5) for i,k in enumerate(graphs)]
        for r in pool.imap(task,jobs):
            rows.extend(r)
            if len(rows)%96==0:print(len(rows)-768,round(time.time()-t,1),flush=True)
    assert len(rows)==2304
    save(rows,'bracket_')

