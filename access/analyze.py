"""Within-label contrasts. Frozen filter at review distinguishes membership from opening."""
import numpy as np,pandas as pd
d=pd.read_csv('blocks.csv');assert len(d)==2560 and d.seed.nunique()==64
k=['seed','policy','block']
base=pd.read_csv('../extra/blocks.csv').query('lam==1').set_index(k).sort_index()
rep=d.query('policy=="C" or policy=="H"').set_index(k).sort_index()
assert base.index.equals(rep.index)
assert np.allclose(base.Q,rep.Q,atol=5e-13,rtol=0)
for item in ['cuts','reviews','accel','caps']:
    assert np.array_equal(base[item],rep[item]),item
print('Reference check: 1280 blocks, max Q discrepancy',abs(base.Q-rep.Q).max())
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
lab=['H','disconnected','detour']
rows=[(a,b) for b in ['C','H'] for a in lab if a!=b]+[('disconnected','detour')]
x=np.column_stack([(q[a]-q[b]).to_numpy() for a,b in rows])
rng=np.random.default_rng(382015)
rep=x[rng.integers(0,len(x),(30000,len(x)))].mean(axis=1)
m=x.mean(axis=0);se=rep.std(axis=0,ddof=1)
critical=np.percentile(np.abs((rep-m)/se).max(axis=1),95)
f=pd.DataFrame(dict(label=[a+' minus '+b for a,b in rows],wins=(x>0).sum(axis=0),estimate=m,sim_lo=m-critical*se,sim_hi=m+critical*se))
f.to_csv('effects.csv',index=False)
print(f.round(4).to_string(index=False))
