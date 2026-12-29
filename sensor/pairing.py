"""Validate common histories, assess errors tradeoff and aggregate paired policy comparisons."""
import numpy as np, pandas as pd
from analyze import read,save,readset,qtable,contrasts
from scipy.stats import rankdata
b,e=readset(['final'])
q=qtable(b,'four');assert len(q)==512
rng=np.random.default_rng(8709500)
save(contrasts('plot',[('four',q,[(k,'O') for k in ['C','H','yoked','S','one','short']])],rng),'plot_effects')
d=read('states')
y=d.sep.to_numpy().astype(bool)
s=d.instant.to_numpy().astype(bool)
l=d.stable.to_numpy().astype(bool)
print('Area speed', (rankdata(abs(d.v))[y].mean()-(y.sum()+1)/2)/(~y).sum())
print('Area phase', (rankdata(abs(d.x))[y].mean()-(y.sum()+1)/2)/(~y).sum())
# Stable rule rejects some of the positive speed tests, with no reverse switches.
w=pd.DataFrame({'seed':d.seed,'n':1,'sep':y,'det':~y,'S':s,'L':l,'S0':s&~y,'S1':s&y,'L0':l&~y,'L1':l&y}).groupby('seed').sum().reindex(q.index,fill_value=0)
def rates(a):
 a=np.atleast_2d(a).T
 n,sep,det,S,L,S0,S1,L0,L1=a
 return np.stack([S1/sep,L1/sep,S0/det,L0/det,S1/S,L1/L,(L1-S1)/sep,(L0-S0)/det,L1/L-S1/S],axis=1)*100
x=rates(w.to_numpy().sum(axis=0)).ravel()
def block():
 ids=rng.integers(0,len(w),size=(500,len(w)))
 return rates(w.to_numpy()[ids].sum(axis=1))
u=np.vstack([block() for _ in range(60)]);se=u.std(axis=0,ddof=1)
v=np.quantile(np.max(abs(u-x)/se,axis=1),.95)
t=pd.DataFrame(dict(rate=['S recall','L recall','S FPR','L FPR','S PPV','L PPV','recall change','FPR change','PPV change'],estimate=x,lo=x-v*se,hi=x+v*se))
save(t,'paired_rates')
print(t.round(3).to_string(index=False))
w['unmatched']=(w.S0+w.sep-w.S1)>0;w['unmatchedLag']=(w.L0+w.sep-w.L1)>0
for nm,k in [('S','unmatched'),('one','unmatchedLag')]:
 g=e[e.pol=='O'].groupby('seed');h=e[e.pol==nm].groupby('seed')
 cols=['tick','edge','act']
 for i in q.index:
    t=g.get_group(i)[cols].to_numpy() if i in g.groups else np.empty((0,3))
    r=h.get_group(i)[cols].to_numpy() if i in h.groups else np.empty((0,3))
    assert np.array_equal(t,r)==(not bool(w.loc[i,k]))
 print(nm,'identical histories',(~w[k]).sum())
save(w.reset_index(),'agreementLag')
a=e.query('pol=="short" or pol=="yoked"').copy();a['birth']=a.tick-a.age
a['correct']=a.act*a.sep
a['false']=a.act*(1-a.sep)
r=a.groupby(['pol','repeat'])[['eligible','act','correct','false']].sum()
print(r)
save(r.reset_index(),'retries')
print('Gap differences vs O',q.sub(q.O,axis=0).mean().round(4))
print('Distribution R-O', (q.short-q.O).describe())
save(pd.DataFrame([{'criterion':k,'mean':d.mean(),'mae':abs(d).mean(),'median':d.median(),'same_score':(d==0).sum(),'wins':(d>0).sum(),'n':len(d),'q05':d.quantile(.05),'q95':d.quantile(.95)}for k in ['S','one','short'] for d in [q[k]-q.O]]),'gaps')
# At first review stage, the local lag test dominates a threshold that merely eliminates tiny speeds in false-alarm control.
# Scores are computed independently of the offline ROC calculation.

