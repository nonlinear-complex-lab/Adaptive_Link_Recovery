"""Descriptive sensitivity of the prior secant to paired endpoint sampling."""
import numpy as np
import pandas as pd
from pathlib import Path
import os
os.chdir(Path(__file__).resolve().parent)
data=pd.read_csv('calibration_raw.csv')
data['score']=data[[f'q{k}' for k in range(5,11)]].mean(axis=1)
p=data.pivot(index=['N','label','variant'],columns='rule',values='score')
means=(100*(p.H-p.C)).unstack()[['draw','cap']]
assert len(means)==32
rng=np.random.default_rng(260114)
B=30000
boot=[]
for n in [64,128]:
    x=means.loc[n]
    assert np.array_equal(x.index,np.arange(168400,168416))
    boot.append(x.to_numpy()[rng.integers(0,16,(B,16))].mean(1))
a,b=means.mean()
assert np.array_equal(np.round([a,b],2),[-2.21,4.91])
bs=(boot[0]+boot[1])/2
z0,z1=bs.T
den=z1-z0
with np.errstate(divide='ignore',invalid='ignore'):
    root=-z0/den
finite=root[np.isfinite(root)]
lo,med,hi=np.quantile(finite,[.025,.5,.975])
result=pd.DataFrame([dict(archived_scheduled=a,archived_angular=b,
        frozen_secant_root=2.21/7.12,unrounded_secant_root=-a/(b-a),
        resamples=B,zero_slopes=int((den==0).sum()),negative_slopes=int((den<0).sum()),
        outside_unit=int(((finite<0)|(finite>1)).sum()),
        p025=lo,median=med,p975=hi)])
result.to_csv('calibration.csv',index=False)
print(result.T.to_string())
