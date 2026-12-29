"""Intentional stress test after seeing the regular grid. New phase offsets clustered near the predicted crossing."""
import validate as sim
import predict as p
from predict import *
from multiprocessing import Pool
import sys
base=sim.state
def stress(i,a,b,c,kind,K):
 t,z,E,_=base(i,a,b,c,kind,K)
 return t*20,z*6,E,[10]*3
sim.state=stress
rows=[]
for a,b,c in cases[1:]:
 for kind in ['line','star','clique']:
  for i in range(20,30):
   g=call(a,b,c,0,[0]*3)[-2]
   for offset in [-.18,-.08,-.03,-.01,.01,.03,.08,.18]:
    y=g+offset;ans=call(a,b,c,y,[0]*3)
    rows.append([a,b,c,kind,1,i,y,*ans[:-1],0,ans[-1]])
d=pd.DataFrame(rows,columns='a b c geometry K seed y x v ex ey boundary cert rigid'.split())
assert all(d.rigid!=0)
with Pool(int(sys.argv[1]) if len(sys.argv)>1 else 1) as pool:
 z=pool.map(sim.simulate,d.itertuples(name=None),chunksize=8)
d[['tc0','ta0','tb0','gain0','tc','ta','tb','gain']]=np.array(z)
d['correct']=np.sign(d.gain)==d.rigid
d['margin']=abs(d.y-d.boundary).round(3)
print(d.groupby('margin').correct.agg(['sum','mean','size']))
print(d.groupby('geometry').correct.agg(['sum','mean','size']))
print('dt switches',sum(np.sign(d.gain)!=np.sign(d.gain0)),max(abs(d.gain-d.gain0)))
d.drop(columns=['ex','ey','cert']).to_csv('stress.csv',index=False)
