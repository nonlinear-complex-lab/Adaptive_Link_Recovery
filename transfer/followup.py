"""Grid refutation and independent follow-up checks. See followup.md."""
from pathlib import Path
import sys
sys.dont_write_bytecode=True
import numpy as np
import pandas as pd
from forecast import graphs,summarize
levels=[0.,.25,.3125,.375,.50,1.]
def load(followup):
    prefix='bracket_' if followup else ''
    a=pd.read_csv(f'../net/{prefix}scores.csv')
    subset=levels if followup else [.25,.50]
    frames={}
    for j,g in enumerate(graphs):
        k=a[(a.graph==g)&a.lam.isin(subset)]
        q=k.pivot(index=['seed','lam'],columns='policy',values='Q')
        d=(100*(q.H-q.C)).unstack()
        start=(761000 if followup else 661000)+1000*j
        assert np.array_equal(d.columns.to_numpy(),subset)
        assert np.array_equal(d.index,np.arange(start,start+(64 if followup else 24)))
        assert np.isfinite(d.to_numpy()).all()
        frames[g]=d
    return frames

def pooled(frames,followup):
    rng=np.random.default_rng(162977+int(followup))
    grid=levels if followup else [.25,.5]
    groups={}
    for g,frame in frames.items():
        x=frame.to_numpy()
        n=len(x)
        # Multinomial counts give the same bootstrap law as sampling entire rows with replacement.
        weights=rng.multinomial(n,np.full(n,1./n),size=30000)
        groups[g]=pd.DataFrame(np.vstack([x.mean(0),weights@x/n]),columns=grid)
    pooled=sum(groups.values())/len(groups)
    rows={}
    for l in grid:
        rows['mean_'+str(l)] = pooled[l]
    if followup:
        rows['mean_0.5_minus_0.25']=pooled[.5]-pooled[.25]
        rows['mean_0.375_minus_0.3125']=pooled[.375]-pooled[.3125]
    hi,lo=(.375,.3125) if followup else (.5,.25)
    for g,v in groups.items():
        rows[f'{g}_{hi}_minus_{lo}']=v[hi]-v[lo]
    matrix=pd.DataFrame(rows)
    assert matrix.shape==(30001,11 if followup else 5)
    mean=matrix.iloc[0]
    bs=matrix.iloc[1:]
    se=bs.std(ddof=1)
    c=np.quantile(((bs-mean)/se).abs().max(axis=1),.95)
    ans=pd.DataFrame({'pp':mean,'bootstrap_se':se,'critical':c,'sim_lower':mean-c*se,'sim_upper':mean+c*se})
    name='followup' if followup else 'first'
    ans.index.name='contrast'
    ans.to_csv('pooled_'+name+'.csv')
    print(ans.round(4).to_string())
    return ans

def check(f):
    src=pd.read_csv('../net/bracket_effects.csv').set_index(['graph','lam'])
    rows=[]
    for g,df in f.items():
        for l,pp in df.mean().items():
            cell=src.loc[(g,l)]
            assert abs(cell.estimate-pp)<1.e-9
            r=dict(graph=g,lam=l,pp=pp,sim_lower=cell.sim_lo,sim_upper=cell.sim_hi)
            for key,w in [('secant',l),('envelope',min(1.,l/max(1.-l,1e-12)))]:
                score=-2.21+7.12*w
                same=bool(np.sign(score)==np.sign(pp))
                r[key]=score
                r[key+'_same_sign']=same
                r[key+'_verdict']='unresolved' if cell.sim_lo<=0<=cell.sim_hi else ('supported' if same else 'contradicted')
                r[key+'_error']=score-pp
                r[key+'_value_covered']=cell.sim_lo<=score<=cell.sim_hi
            rows.append(r)
    out=pd.DataFrame(rows)
    s,b=summarize(out)
    out.to_csv('followup_cells.csv',index=False)
    s.to_csv('followup_scores.csv',index=False)
    b.to_csv('followup_brackets.csv',index=False)
    print(out[['graph','lam','pp','sim_lower','sim_upper','secant','secant_value_covered']].round(4).to_string(index=False))
    print(s.round(4).to_string(index=False))
    print(b.round(4).to_string(index=False))
    print('Forecast within intervals:',out.secant_value_covered.sum(),out.envelope_value_covered.sum())
if __name__=='__main__':
    pooled(load(False),False)
    fresh=load(True)
    pooled(fresh,True)
    check(fresh)
