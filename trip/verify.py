"""Cross-check H2 and C against the independent archived policy kernel."""
from pathlib import Path
import ctypes as c
import csv,os
import numpy as np
os.chdir(Path(__file__).resolve().parent)
F=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')
solver=c.CDLL('./original.so').evolve
solver.argtypes=[c.c_int]*3+[c.c_double]*3+[c.c_int]*2+[F]*4+[c.c_int,F,F]
solver.restype=c.c_int
def test(n,label,dt,pol):
 rng=np.random.default_rng([39281,n,label]);w=.018*rng.standard_normal(n)
 x=rng.uniform(-np.pi,np.pi,n);x=(np.diff(x)+np.pi)%(2*np.pi)-np.pi
 stride=round(20000/dt)
 out=np.empty((10,2));ev=np.empty((30000,14));sn=np.zeros(10*2*(n-1)+1)
 m=solver(n-1,10*stride,stride,dt,.25,128.,2000000000,1 if pol=='H' else 4,x,np.diff(w),out,ev,len(ev),np.array([.5,1.,0.,2.,.5]),sn)
 assert m>=0
 ev=ev[:m]; a=ev[(ev[:,2]==0)&(ev[:,4]==1)]
 return 100*out[4:,0].mean(),a
if __name__=='__main__':
 with open('original_check.csv','w') as f:
  out=csv.writer(f);out.writerow('N label policy paired_Q_percent original_Q_percent delta_pp same_actions'.split())
  for file in sorted(Path('raw').glob('*.npz')):
   n,label,dt=file.stem.split('_');r=np.load(file);s=r['summary']
   for idx,p in enumerate(['H','C']):
    score,a=test(int(n),int(label),float(dt),p)
    same=np.array_equal(r['rows'][:,1:3],a[:,:2]) if idx==0 else len(a)==0
    paired=s[idx]*s[7]
    out.writerow([n,label,p,paired,score,paired-score,int(same)])
    f.flush()
