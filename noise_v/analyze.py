"""Validate the individual gates and compute whole-start simultaneous intervals."""
import numpy as np,pandas as pd
from settings import eps,arms
d=pd.read_csv('blocks.csv',float_precision='round_trip')
e=pd.read_csv('events.csv',float_precision='round_trip')
names=[a[0] for a in arms]
assert set(d.seed)==set(range(934000,934064))
assert set(d.policy)==set(names) and len(d)==64*len(names)*10
assert set(d.block)==set(range(1,11))
assert not d.duplicated(['seed','policy','block']).any()
assert e.tick.ge(0).all() and e.tick.lt(500000).all() and e.phase.abs().lt(np.pi/4).all()
assert not e.duplicated(['seed','policy','index']).any() and 'C' not in set(e.policy)
seeds={s:np.random.default_rng([76543219,s]).standard_normal(10000) for s in range(934000,934064)}
settings={name:(code,sd,th) for name,code,sd,th in arms}
for (seed,policy),q in e.groupby(['seed','policy']):
    code,sd,th=settings[policy]
    assert np.array_equal(np.arange(len(q)),q['index']) and q.tick.is_monotonic_increasing
    assert np.max(abs(q.velocity.to_numpy()+sd*seeds[seed][:len(q)]-q.sensor.to_numpy()))<1e-15
    allowed=1 if policy=='H' else (q.separated if policy=='oracle' else q.sensor.abs()>th)
    assert q.command.eq(allowed).all()
e['block']=e.tick//50000+1
e['tp']=e.command*e.separated
e['fp']=e.command-e.tp
e['fn']=e.separated-e.tp
e['tn']=1-e.separated-e.fp
keys=['seed','policy','block']
u=d.set_index(keys).join(e.groupby(keys)[['tp','fp','fn','tn']].sum()).fillna(0)
assert u.accel.eq(u.tp+u.fp).all()
assert u.reviews.ge(u.tp+u.fp+u.tn+u.fn).all()
sc=u[u.index.get_level_values('block')>=5].groupby(['seed','policy']).sum()
sc['Q']/=6.
sc.to_csv('scores.csv')
st=sc.groupby('policy').mean().reindex(names)
for k in ['tp','fp','fn','tn']:
    st[k]=np.rint(64*st[k]).astype(int)
st['sensitivity']=st.tp/(st.tp+st.fn)
st['FPR']=st.fp/(st.fp+st.tn)
st['precision']=st.tp/(st.tp+st.fp)
st['accuracy']=(st.tp+st.tn)/(st.tp+st.tn+st.fp+st.fn)
st.to_csv('levels.csv')
print(st.round(5).to_string())
q=100*sc.Q.unstack()
pairs=[(l,r) for j,l in enumerate(names) for r in names[:j]]
x=np.column_stack([(q[l]-q[r]).to_numpy() for l,r in pairs])
idx=np.random.default_rng(1459087).integers(0,64,(30000,64))
bs=np.vstack([x[g].mean(axis=1) for g in np.array_split(idx,30)])
m=x.mean(axis=0)
se=bs.std(axis=0,ddof=1)
z=np.abs((bs-m)/np.where(se==0,1,se))
k=np.quantile(z.max(axis=1),.95)
r=pd.DataFrame(dict(lhs=[a for a,b in pairs],rhs=[b for a,b in pairs],wins=(x>0).sum(axis=0),ties=(x==0).sum(axis=0),estimate=m,sim_lo=m-k*se,sim_hi=m+k*se,se=se,critical=k))
r.to_csv('effects.csv',index=False)
print(r.round(5).to_string(index=False))
