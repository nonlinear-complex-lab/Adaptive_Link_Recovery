from pathlib import Path
import numpy as np,pandas as pd,os
os.chdir(Path(__file__).resolve().parent)
b=pd.read_csv('blocks.csv')
assert len(b)==1920 and (b.groupby(['label','law','H']).size()==10).all() and not b.duplicated(['label','law','H','block']).any()
q=b[b.block>=5].groupby(['label','law','H']).agg({'Q':'mean','openings':'sum','reviews':'sum','accelerations':'sum','capped':'sum'}).reset_index()
q.to_csv('scores.csv',index=False)
out=q.groupby(['law','H'])[['Q','openings','reviews','accelerations','capped']].mean()
out.to_csv('means.csv')
print(out.to_string())
p=q.pivot(index='label',columns=['law','H'],values='Q')
assert p.shape==(32,6) and p.notna().all().all()
idx=np.random.default_rng(537000).integers(0,32,(30000,32))
res=[]
for ctl in ['constant','slow']:
 a,b=[(p[l,1]-p[l,0]).to_numpy()*100 for l in ['phase',ctl]]
 x=np.column_stack([a,b,a-b])
 v=x.mean(axis=0);boot=x[idx].mean(axis=1)
 sd=boot.std(axis=0,ddof=1)
 cr=np.quantile(np.max(abs((boot-v)/np.where(sd>0,sd,1)),axis=1),.95)
 for i,measure in enumerate(['phase',ctl,'difference']):
  lo,hi=np.quantile(boot[:,i],[.025,.975])
  res.append(dict(control=ctl,contrast=measure,estimate=v[i],simlo=v[i]-cr*sd[i],simhi=v[i]+cr*sd[i],positive=(x[:,i]>0).sum(),ties=(x[:,i]==0).sum(),critical=cr,lo=lo,hi=hi))
result=pd.DataFrame(res);result.to_csv('effects.csv',index=False)
print(result.to_string(index=False))
