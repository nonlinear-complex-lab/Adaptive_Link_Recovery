"""Five-contrast matched bootstrap family as fixed in design.txt."""
import numpy as np,pandas as pd
from scipy.stats import t
scores=pd.read_csv('scores.csv');bl=pd.read_csv('blocks.csv')
key=['seed','lam','policy']
assert len(scores)==144 and len(bl)==1440
check=bl.query("block>=5").groupby(key).agg(dict(Q='mean',cuts='sum',accel='sum',reviews='sum',caps='sum'))
assert np.allclose(scores.set_index(key).sort_index()[check.columns],check)
paired=scores.pivot(index=['seed','lam'],columns='policy')
g=(100*(paired.Q.H-paired.Q.C)).unstack()
assert list(g)==[.25,.5,1] and list(g.index)==list(range(881000,881024))
g['interior']=g[.5]-g[.25];g['upper']=g[1]-g[.5]
g.to_csv('gains.csv')
x=g.to_numpy()
idx=np.random.default_rng(225141).integers(0,24,(30000,24))
rep=x[idx].mean(axis=1);mean=x.mean(axis=0);se=rep.std(axis=0,ddof=1)
critical=np.percentile(np.abs((rep-mean)/se).max(axis=1),95)
half=t.ppf(.975,23)*x.std(axis=0,ddof=1)/np.sqrt(24)
f=pd.DataFrame(dict(label=list(g),n=24,wins=(x>0).sum(axis=0),estimate=mean,se=se,sim_lo=mean-critical*se,sim_hi=mean+critical*se,tlo=mean-half,thi=mean+half))
f.to_csv('effects.csv',index=False,float_format='%.12g')
levels=scores.groupby(['lam','policy']).mean(numeric_only=True).drop(columns='seed')
levels.to_csv('levels.csv')
print(levels.round(4).to_string())
print(f.round(4).to_string(index=False))

