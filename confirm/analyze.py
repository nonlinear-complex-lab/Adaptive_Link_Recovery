"""Within-label contrasts. Frozen filter at review distinguishes membership from opening."""
import numpy as np,pandas as pd
d=pd.read_csv('blocks.csv');assert len(d)==4800 and d.seed.nunique()==96
assert set(d.seed)==set(range(871000,871096))
for seed,rows in d.query('policy=="thinning"').groupby('seed'):
    coins=np.random.default_rng([10000231,seed]).integers(0,1023,size=100000,dtype=np.int32)
    start=0
    for r in rows.sort_values('block').itertuples():
        stop=start+int(r.eligible_dis+r.eligible_det)
        assert (coins[start:stop]<183).sum()==r.accel
        start=stop
k=['seed','policy','block']
print("All 960 thinning blocks match the independent random sequence")
assert (d.accel==d.issued_det+d.issued_dis).all()
for stem,mode,other in [('det','detour','disconnected'),('dis','disconnected','detour')]:
    yes=d.policy.isin(['H',mode])
    assert (d.loc[yes,'issued_'+stem]==d.loc[yes,'eligible_'+stem]).all()
    assert (d.loc[d.policy==other,'issued_'+stem]==0).all()
score=d[d.block>=5].drop(columns=['block']).groupby(k[:2]).sum()
score['Q']/=6
score.to_csv('scores.csv')
stats=score.groupby('policy').mean()
stats.to_csv('levels.csv')
print(stats.round(4).to_string())
q=100*score.Q.unstack()
lab=['C','H','detour','thinning','disconnected']
rows=[(a,b) for i,a in enumerate(lab) for b in lab[:i]]
x=np.column_stack([(q[a]-q[b]).to_numpy() for a,b in rows])
rng=np.random.default_rng(382015)
rep=x[rng.integers(0,len(x),(30000,len(x)))].mean(axis=1)
m=x.mean(axis=0);se=rep.std(axis=0,ddof=1)
critical=np.percentile(np.abs((rep-m)/se).max(axis=1),95)
f=pd.DataFrame(dict(label=[a+' minus '+b for a,b in rows],wins=(x>0).sum(axis=0),estimate=m,sim_lo=m-critical*se,sim_hi=m+critical*se))
f.to_csv('effects.csv',index=False)
print(f.round(4).to_string(index=False))
