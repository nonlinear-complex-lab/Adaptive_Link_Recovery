"""Verify short-horizon signs and the accounting identity from integrated time records."""
import numpy as np
import pandas as pd
from pathlib import Path
root=Path(__file__).resolve().parent/'local'
u,v,w=[pd.read_csv(root/(n+'.csv')) for n in ('validated','stress','repeat')]
assert [len(x) for x in (u,v,w)]==[4891,1440,770]
for x in [u,v]:
    expected=2*(x.b*x.c*(x.tc-x.ta)+x.a*x.c*(x.tc-np.maximum(x.ta,x.tb))-x.a*x.b*x.tb)/((x.a+x.b+x.c)**2*480)
    assert max(abs(x.gain-expected))<2e-10
    assert (np.sign(x.gain)==np.sign(x.gain0)).all()
k=u.cert!=0
assert sum(k)==1799 and (np.sign(u.gain[k])==u.cert[k]).all()
assert (np.sign(u.gain)==u.rigid).all()
assert (np.sign(v.gain)!=v.rigid).sum()==11
assert (np.sign(w.gain)==np.sign(w.pred)).all()
assert (w.gain>0).sum()==392 and ((w.gain>0)&(w.n>0)).sum()==183
print('All local pair-time balances, grid signs and recurrence counts agree.')

