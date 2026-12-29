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
    assert np.max(abs((q.past.to_numpy()+sd*seeds[seed][:len(q),1])*mature.to_numpy()-q.prev_sensor.to_numpy()))<1e-15
    gate=mature&(q.sensor.abs()>th)&((q.sensor-q.prev_sensor).abs()<=0.1*q.sensor.abs())
    allowed=1 if policy=='H' else (q.separated if policy=='O' else gate)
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
pairs=[(l,r) for j,l in enumerate(names) for r in names[:j]]
x=np.column_stack([(q[l]-q[r]).to_numpy() for l,r in pairs])
idx=np.random.default_rng(1459088).integers(0,96,(30000,96))
bs=np.vstack([x[g].mean(axis=1) for g in np.array_split(idx,30)])
m=x.mean(axis=0)
se=bs.std(axis=0,ddof=1)
z=np.abs((bs-m)/np.where(se==0,1,se))
k=np.quantile(z.max(axis=1),.95)
r=pd.DataFrame(dict(lhs=[a for a,b in pairs],rhs=[b for a,b in pairs],wins=(x>0).sum(axis=0),ties=(x==0).sum(axis=0),estimate=m,sim_lo=m-k*se,sim_hi=m+k*se,se=se,critical=k))
r.to_csv('effects.csv',index=False)
print(r.round(5).to_string(index=False))

# Additional descriptive checks on a common sample, without changing actions.
# For V observed now, the lagged independent reading must lie in
# [V-delta*|V|, V+delta*|V|]. Integrate in the standardized current error.
from scipy.special import ndtr
def conditional_acceptance(v,p,sd,k):
    if sd==0:
        return ((abs(v)>eps)&(abs(v-p)<=.1*abs(v))).astype(float)
    nodes,weights=np.polynomial.legendre.leggauss(k)
    def integral(lo,hi):
        mid=.5*(lo+hi);scale=.5*(hi-lo)
        z=mid[:,None]+scale[:,None]*nodes[None,:]
        w=v[:,None]+z*sd
        bands=ndtr((w+.1*abs(w)-p[:,None])/sd)-ndtr((w-.1*abs(w)-p[:,None])/sd)
        return scale*((np.exp(-.5*z**2)*bands)@weights)/np.sqrt(2*np.pi)
    lo=np.full(len(v),-10.)
    hi=-lo
    return integral(lo,np.clip((-eps-v)/sd,lo,hi))+integral(np.clip((eps-v)/sd,lo,hi),hi)
common=e[(e.policy=='O')&(e.tick>=200000)]
v=common.velocity.to_numpy();p=common.past.to_numpy()
young=common.age.to_numpy()<100
sep=common.separated.to_numpy()==1
obs=[]
for name,code,sd,th in arms:
    if code!=3:continue
    ref=conditional_acceptance(v,p,sd,128)
    assert max(abs(ref-conditional_acceptance(v,p,sd,80)))<1e-8
    ref[young]=0
    lock=conditional_acceptance(np.array([0.]),np.array([0.]),sd,128)[0]
    assert lock<=(np.arctan(1.1)-np.arctan(.9))/np.pi+1e-14
    obs.append(dict(policy=name,sigma=sd,separated=sep.sum(),detour=(~sep).sum(),
        FPR=ref[~sep].mean(),sensitivity=ref[sep].mean(),locked=lock))
obs=pd.DataFrame(obs)
obs.to_csv('common.csv',index=False)
print(obs.to_string(index=False))
