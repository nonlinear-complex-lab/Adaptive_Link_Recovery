"""Validate the individual gates and compute whole-start simultaneous intervals."""
import numpy as np,pandas as pd
from settings import eps,arms
d=pd.read_csv('blocks.csv',float_precision='round_trip')
e=pd.read_csv('events.csv',float_precision='round_trip')
names=[a[0] for a in arms]
assert set(d.seed)==set(range(944000,944096))
assert set(d.policy)==set(names) and len(d)==96*len(names)*10
assert set(d.block)==set(range(1,11))
assert not d.duplicated(['seed','policy','block']).any()
assert e.tick.ge(0).all() and e.tick.lt(500000).all() and e.phase.abs().lt(np.pi/4).all()
assert not e.duplicated(['seed','policy','index']).any() and 'C' not in set(e.policy)
seeds={s:np.random.default_rng([76543220,s]).standard_normal((10000,2)) for s in range(944000,944096)}
settings={name:(code,sd,th) for name,code,sd,th in arms}
for (seed,policy),q in e.groupby(['seed','policy']):
    code,sd,th=settings[policy]
    assert np.array_equal(np.arange(len(q)),q['index']) and q.tick.is_monotonic_increasing
    assert np.max(abs(q.velocity.to_numpy()+sd*seeds[seed][:len(q),0]-q.sensor.to_numpy()))<1e-15
    mature=q.age>=100
    first=(q.retry==0)
    lag=(q.past.to_numpy()+sd*seeds[seed][:len(q),1])*mature.to_numpy()
    assert np.max(abs(lag[first]-q.prev_sensor.to_numpy()[first]))<1e-15
    assert q.retry.between(0,3).all()
    # Reuse, without remeasuring, the immediately preceding eligible sample.
    prev=q.groupby('edge')[['tick','age','command','sensor','velocity','retry']].shift()
    idx=~first
    assert (q.tick[idx]-prev.tick[idx]).eq(100).all()
    assert (q.age[idx]-prev.age[idx]).eq(100).all()
    assert (q.retry[idx]-prev.retry[idx]).eq(1).all()
    assert prev.command[idx].eq(0).all()
    assert q.prev_sensor[idx].eq(prev.sensor[idx]).all()
    assert q.past[idx].eq(prev.velocity[idx]).all()
    gate=mature&(q.sensor.abs()>th)&((q.sensor-q.prev_sensor).abs()<=0.1*q.sensor.abs())
    allowed=gate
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
    st[k]=np.rint(96*st[k]).astype(int)
st['sensitivity']=st.tp/(st.tp+st.fn)
st['FPR']=st.fp/(st.fp+st.tn)
st['precision']=st.tp/(st.tp+st.fp)
st['accuracy']=(st.tp+st.tn)/(st.tp+st.tn+st.fp+st.fn)
st.to_csv('levels.csv')
print(st.round(5).to_string())
q=100*sc.Q.unstack()
single=pd.read_csv('../lag_noise/scores.csv',float_precision='round_trip').set_index(['seed','policy'])
q=q.join(100*single.Q.unstack(),validate='one_to_one')
assert len(q)==96 and q.notna().all().all()
pairs=[(l,r) for l,v in zip(names,['lag','s1','s10','s30','s100']) for r in ['C','H','O',v]]
pairs.extend([(l,'retry') for l in names[1:]])
assert len(pairs)==24
x=np.column_stack([(q[l]-q[r]).to_numpy() for l,r in pairs])
idx=np.random.default_rng(1459089).integers(0,96,(30000,96))
bs=np.vstack([x[g].mean(axis=1) for g in np.array_split(idx,30)])
m=x.mean(axis=0)
se=bs.std(axis=0,ddof=1)
z=np.abs((bs-m)/np.where(se==0,1,se))
k=np.quantile(z.max(axis=1),.95)
r=pd.DataFrame(dict(lhs=[a for a,b in pairs],rhs=[b for a,b in pairs],wins=(x>0).sum(axis=0),ties=(x==0).sum(axis=0),estimate=m,sim_lo=m-k*se,sim_hi=m+k*se,se=se,critical=k))
r.to_csv('effects.csv',index=False)
print(r.round(5).to_string(index=False))

