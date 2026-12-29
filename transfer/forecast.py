"""Blind means in percentage points, determined before reading the new integrations."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
import os
os.chdir(Path(__file__).resolve().parent)
grid = np.linspace(0., 1., 5)
shape = np.minimum(1., grid / np.maximum(1 - grid, 1.e-12))
predictions = {'secant':-2.21+7.12*grid, 'envelope':-2.21+7.12*shape}
graphs = ['path','tree','bypass']
labels = [661000,662000,663000]
def evaluate(frame):
    sub=frame[(frame.graph.isin(graphs))&(frame.lam.isin(grid))]
    assert set(sub.policy)=={'C','H'}
    rng=np.random.default_rng(277486)
    matrices=[];boot=[];ids=set()
    for g,base in zip(graphs,labels):
        points=[]
        for arm in ['C','H']:
            z=sub[(sub.graph==g)&(sub.policy==arm)].pivot(index='seed',columns='lam',values='Q')
            assert np.array_equal(z.columns.to_numpy(),grid)
            assert np.array_equal(z.index.to_numpy(),np.arange(base,base+24))
            assert np.isfinite(z).all().all() and (z<=1).all().all() and (z>=1/64).all().all()
            points.append(z.to_numpy())
        assert not ids.intersection(set(z.index))
        ids.update(z.index)
        x=100*(points[1]-points[0])
        matrices.append(x)
        n=len(x)
        boot.append(x[rng.integers(n,size=(30000,n))].mean(1))
    assert not ids.intersection(range(168400,168416))
    mx=np.column_stack(matrices)
    bs=np.column_stack(boot)
    mu=mx.mean(0)
    sd=bs.std(0,ddof=1)
    assert sd.min()>0
    q=np.quantile(np.max(np.abs((bs-mu)/sd),axis=1),.95)
    d=q*sd
    ci=t.ppf(.975,n-1)*mx.std(0,ddof=1)/np.sqrt(n)
    out=pd.DataFrame(dict(graph=np.repeat(graphs,len(grid)),lam=np.tile(grid,len(graphs)),n=n,pp=mu,
                        critical=q,sim_lower=mu-d,sim_upper=mu+d,t_lower=mu-ci,t_upper=mu+ci))
    for key,p in predictions.items():
        pred=np.tile(p,len(graphs))
        out[key]=pred
        out[key+'_error']=pred-mu
        out[key+'_same_sign']=(np.sign(pred)==np.sign(mu))
        out[key+'_verdict']=np.where(np.abs(mu)<=d,'unresolved',
                     np.where(np.sign(pred)==np.sign(mu),'supported','contradicted'))
    return out

def summarize(out):
    rows=[];brackets=[]
    for graph in graphs+['external','all']:
        if graph=='external': a=out[out.graph!='path']
        elif graph=='all': a=out
        else: a=out[out.graph==graph]
        if graph in graphs:
            for k in range(1,len(a)):
                lo,hi=a.iloc[k-1],a.iloc[k]
                if lo.pp*hi.pp<=0:
                    brackets.append(dict(graph=graph,lower=lo.lam,upper=hi.lam,low_pp=lo.pp,high_pp=hi.pp))
        for key in predictions:
            err=a[key+'_error']
            v=a[key+'_verdict']
            rows.append(dict(graph=graph,predictor=key,cells=len(a),bias_pp=err.mean(),
             mae_pp=err.abs().mean(),same_sign=a[key+'_same_sign'].sum(),
             supported=(v=='supported').sum(),contradicted=(v=='contradicted').sum(),
             unresolved=(v=='unresolved').sum()))
    return pd.DataFrame(rows),pd.DataFrame(brackets,columns=['graph','lower','upper','low_pp','high_pp'])

if __name__=='__main__':
    out=evaluate(pd.read_csv('../net/scores.csv'))
    summary,brackets=summarize(out)
    out.to_csv('cells.csv',index=False)
    summary.to_csv('scores.csv',index=False)
    brackets.to_csv('brackets.csv',index=False)
    print(out[['graph','lam','pp','sim_lower','sim_upper','secant','envelope']].round(3).to_string(index=False))
    print(summary.round(3).to_string(index=False))
    print(brackets.round(3).to_string(index=False))
