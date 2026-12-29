"""Policy inputs at an open edge. Reachability and all other observer fields are excluded."""
from math import pi
import numpy as np
from analyze import read,save,readset,qtable,contrasts,diagnose
import pandas as pd
def local(x,v,prev,attempt):
    # prev is absent for an edge open for less than 40 units
    if abs(x)>=pi/4:
        return 'protect'
    if prev is not None and abs(v)>1e-5 and abs(v-prev)<=.1*abs(v):
        return 'accelerate'
    return 'recheck' if attempt<3 else 'protect'
def verify(name):
    d=read(name+'_reviews')
    r=d[d.pol=='short'].copy();r['birth']=r.tick-r.age
    actions=np.array([local(x,v,a if t>=100 else None,k) for x,v,a,t,k in zip(r.x,r.v,r.v40,r.age,r.repeat)])
    assert np.array_equal(actions=='accelerate',r.act==1)
    # A recheck can be censored by gap closure or the simulation horizon.
    g=r.groupby(['graph','seed','edge','birth'])
    assert np.array_equal(g.cumcount(),r.repeat)
    assert (~(g.tick.shift(-1).notna()&(actions!='recheck'))).all()
    pre=r[r.repeat==0].copy()
    pre['ever']=g.act.transform('max')[r.repeat==0].astype(bool)
    pre['prior_missed']=(pre.sep==1)&(pre.eligible==1)&(pre.act==0)
    h=[]
    for graph,v in pre[pre.eligible==1].groupby('graph'):
        a=v[v['sep']==1];b=v[v['sep']==0]
        h.append([name,graph,len(v),len(a),a.act.sum(),a.ever.sum(),len(b),b.act.sum(),b.ever.sum(),int((r.graph==graph).sum())])
    return h
out=[]
for name in ['pilot','final','general','large']:out+=verify(name)
save(pd.DataFrame(out,columns='file graph eligible_first separated_first first_TP later_or_first_given_separation detour_first first_FP later_or_first_given_detour checks'.split()),'rechecks')
b,e=readset(['large'])
q=qtable(b,'eight');assert len(q)==256
g=[('short',t) for t in ['C','H','O','one']]+[('O','C'),('one','O'),('one','C')]
eff=contrasts('size',[('eight',q,g)],np.random.default_rng(541026))
save(eff,'large_effects')
save(b,'large_scores')
save(diagnose(b,e,'size'),'large_diagnosis')
save(b.groupby('pol').mean(numeric_only=True).drop(columns='seed').reset_index(),'large_levels')
print('Graph-free policy replay passed. First-review status and later decisions:')
print(out)
print(eff.round(3).to_string(index=False))

# Passive classification and ratio calibration on the larger held-out graph
from analyze import boot
z=e[(e.pol=='O')&(e.eligible==1)].copy()
m=z.sep==1
g=(z.av>1e-5)&((z.v-z.v40).abs()<=.1*z.av)&(z.age>=100)
print('L at common O reviews, large: TP FP FN TN',sum(g&m),sum(g&~m),sum(~g&m),sum(~g&~m))
print('sensitivity, FPR, precision',g[m].mean(),g[~m].mean(),m[g].mean())
t=q[['short','O']].sub(q.C,axis=0).to_numpy()
f=boot(t,np.random.default_rng(566628))
r=t[:,0].mean()/t[:,1].mean()
s=np.quantile(f[:,0]/f[:,1],[.025,.975])
print('gain ratio, percentile interval, nonpositive reference gains',r,s,(f[:,1]<=0).sum())
save(pd.DataFrame([dict(recall=g[m].mean(),FPR=g[~m].mean(),ppv=m[g].mean(),ratio=r,lo=s[0],hi=s[1],nonpositive=(f[:,1]<=0).sum())]),'large_summary')
