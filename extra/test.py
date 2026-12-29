import os,sys
os.environ['NET_SPECIALIZED']='1'
import ctypes as ct
import numpy as np,time
from multiprocessing import Pool
from topology import graph
from integrate import run,ip
sys.path.append('../net')
from produce import save
def train(seed):
    b,d=run('modules',seed,0,1)
    return d
def task(job):
    s,lam=job
    pool=np.loadtxt('duration_modules.csv',delimiter=',',skiprows=1,dtype=np.int32)[:,1]
    return [('modules',s,'H' if h else 'C',lam,run('modules',s,h,lam,pool)[0]) for h in (0,1)]
def validate():
    g=graph('modules')
    B=np.eye(64)[g[:,1]]-np.eye(64)[g[:,0]]
    upper=np.linalg.eigvalsh(B.T@B)[-1];d=(np.abs(B@B.T).sum(axis=1)-2).max()
    assert len(g)==67 and d==4 and .4*upper<2 and np.linalg.matrix_rank(B)==63
    assert np.array_equal(np.bincount(g.ravel()).sum(),134)
    test=ct.CDLL("./validate.so").validate
    test.argtypes=[ct.c_int,ip];test.restype=ct.c_double
    err=test(len(g),g)
    print('Edges',len(g),'line degree',int(d),'lambda_max',upper,'dt*lambda_max',.4*upper)
    print('incidence and diffusion max error',err,'BFS pairing matched on 200 random states')
if __name__=='__main__':
    validate()
    if '--only-check' in sys.argv: sys.exit(0)
    t=time.time()
    with Pool(int(os.getenv('WORKERS',4))) as pool:
        trainlabels=list(range(860100,860108))
        records=pool.map(train,trainlabels)
        d=np.concatenate(records)
        assert (d>0).all() and (d<=45000).all()
        np.savetxt('duration_modules.csv',np.column_stack([np.repeat(trainlabels,[len(v) for v in records]),d]),fmt='%d',header='seed,ticks',comments='',delimiter=',')
        print('D pool',len(d),d.mean()*.4,flush=True)
        jobs=[(s,lam) for s in range(861000,861064) for lam in (0,.25,.5,1)]
        allrows=[]
        for rows in pool.imap(task,jobs):
            allrows.extend(rows)
            if len(allrows)%64==0:print(len(allrows),round(time.time()-t,1),flush=True)
    assert len(allrows)==512
    save(allrows)

