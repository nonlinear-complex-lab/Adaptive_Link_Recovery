"""Paired Gaussian noise streams and local velocity gates at eligible reviews."""
from pathlib import Path
from multiprocessing import Pool
import os,csv,sys,ctypes as ct
import numpy as np
sys.path.insert(0,str(Path('../extra').resolve()))
from topology import start
I,D=ct.c_int,ct.c_double
ip,fp=[np.ctypeslib.ndpointer(dtype=t,flags="C_CONTIGUOUS") for t in [np.int32,np.float64]]
lib=ct.CDLL(str(Path(sys.argv[1]).resolve()/'fast.so'))
lib.evolve.argtypes=[I,ip,fp,fp,D,I,D,ip,I,ip,fp,D]
lib.reset.argtypes=[D,D,I,fp,fp]
lib.reset.restype=None
lib.records.argtypes=[]
nsamp=10000
def worker(seed):
    edges,init,dw=start('modules',seed)
    rng=np.random.default_rng([76543219,seed])
    noise=rng.standard_normal(nsamp)
    deadlines=np.zeros(1,np.int32)
    lengths=np.zeros(100000,np.int32)
    rec=np.empty((nsamp,7))
    scores=[]
    events=[]
    for name,policy,sd,cut in arms:
        blocks=np.empty((10,5))
        lib.reset(cut,sd,nsamp,noise,rec)
        k=lib.evolve(len(edges),edges,init,dw,.4,policy,1.,deadlines,1,lengths,blocks,0.)
        assert 0<=k<len(lengths) and (blocks[:,0]>=1/64).all() and (blocks[:,0]<=1.).all()
        z=rec[:lib.records()]
        assert len(z)<nsamp and z[:,6].sum()==blocks[:,3].sum()
        assert (np.abs(z[:,2])<np.pi/4).all()
        scores.extend((seed,name,j+1,*row) for j,row in enumerate(blocks))
        for j,(tick,e,x,v,obs,dis,command) in enumerate(z):
            events.append((seed,name,j,int(tick),int(e),x,v,obs,int(dis),int(command)))
    return scores,events
if __name__=='__main__':
    audit=len(sys.argv)>2 and sys.argv[2]=='audit'
    if audit:
        arms=[('C',0,0.,0.),('H',1,0.,0.),('disconnected',2,0.,0.),('pilot',3,0.,1.e-5)]
        rows=[]
        for k in [871000,871003,871079]:
            rows.extend(worker(k)[0])
        import pandas as pd
        new=pd.DataFrame(rows,columns='seed policy block Q cuts reviews accel caps'.split())
        old=pd.read_csv('../confirm/blocks.csv')
        cols=['seed','policy','block']
        target=new.merge(old,how='inner',on=cols,validate='one_to_one')
        assert len(target)==90
        for f in ['Q','cuts','reviews','accel','caps']:
            d=np.max(abs(target[f+'_x']-target[f+'_y']))
            print(f,d)
            assert d<1e-12
        raise SystemExit
    from settings import arms
    with Pool(min(3,int(os.getenv('WORKERS',3)))) as pool:
        with open('blocks.csv','w') as f,open('events.csv','w') as g:
            w=csv.writer(f);t=csv.writer(g)
            w.writerow('seed policy block Q cuts reviews accel caps'.split())
            t.writerow('seed policy index tick edge phase velocity sensor separated command'.split())
            for j,(blocks,events) in enumerate(pool.imap(worker,range(934000,934064))):
                w.writerows(blocks);t.writerows(events)
                if not (j+1)%8:print(j+1,flush=True)
