"""Joint policy contrasts and local state diagnostics. Starts, not decisions, are resampled."""
from pathlib import Path
import os, numpy as np,pandas as pd
from scipy.stats import rankdata
os.chdir(Path(__file__).resolve().parent)
def read(f):return pd.read_csv(f+'.csv',float_precision='round_trip')
def save(table,path):table.to_csv(path+'.csv',index=False,float_format='%.12g')
def audit():
 b=read('audit_blocks');c=read('../confirm/blocks')
 c['pol']=c.policy.replace('disconnected','O')
 a=b.merge(c,on=['pol','seed','block'])
 assert len(a)==1920 and (a.Q_x-a.Q_y).abs().max()<2e-13 and (a.actions==a.accel).all()
 assert all((a[k+'_x']==a[k+'_y']).all() for k in ['cuts','reviews','caps'])
 g=read('audit_reviews').query("pol=='O'").reset_index(drop=True)
 h=read('audit_lag_reviews')
 assert g.equals(h[g.columns])
 u=read('pilot_reviews').query("pol=='short' and eligible==1").groupby('repeat').act.agg(['size','sum'])
 assert u['size'].tolist()==[2047,1709,1662,1622] and u['sum'].tolist()==[331,44,36,45]
def readset(tags):
 b=pd.concat([read(f+'_blocks') for f in tags],ignore_index=True)
 e=pd.concat([read(f+'_reviews') for f in tags],ignore_index=True)
 if 'repeat' not in e:e['repeat']=0
 e['repeat']=e.repeat.fillna(0).astype(int)
 e['av']=abs(e.v);e['ax']=abs(e.x)
 assert (e.eligible==(e.ax<np.pi/4)).all()
 e['truth']=(e.sep==1)&(e.eligible==1)
 nominal={'H':True,'O':e.sep==1,'S':e.av>1e-5,'low':e.av>1e-6,'high':e.av>1e-4,'phase':e.ax>.09,'product':e.av*e.ax>.09*np.pi/36000}
 if 'v40' in e:
  for a,t in [('lag40',.5),('lag160',.5),('one',.1),('tight',.02),('short',.1),('strict',.02),('wait',.1)]:
   lag=160 if a=='lag160' else 40
   if 'v'+str(lag) in e:nominal[a]=(e.av>1e-5)&((e.v-e['v'+str(lag)]).abs()<=t*e.av)&(e.age>=lag/.4)
 for a,cond in nominal.items():
  m=e.pol==a
  assert (e.act[m]==((e.eligible==1)&cond)[m]).all(),a
 key=['graph','seed','pol']
 assert b.groupby(key).size().eq(10).all()
 assert int(b.actions.sum())==e.act.sum() and b.reviews.sum()==len(e)
 assert not ((e.eligible==0)&(e.act==1)).any()
 if e.repeat.max()>0:
  u=e[e.pol.isin(['short','strict','wait','yoked'])].copy()
  u['birth']=u.tick-u.age
  g=u.groupby(key+['edge','birth'])
  assert (g.cumcount()==u.repeat).all()
  assert ((g.tick.diff().fillna(100)==100)&(g.v.shift().eq(u.v40)|(u.repeat==0))).all()
  assert not ((g.act.shift().fillna(0)>0)|(g.eligible.shift().fillna(1)<1)).any()
 b=b[b.block>4].groupby(key).agg(Q=('Q','mean'),opens=('cuts','sum'),commands=('actions','sum'),checks=('reviews','sum')).reset_index()
 return b,e
def auc(y,x):
 y=np.array(y,dtype=bool)
 if not y.any() or y.all():return np.nan
 return (rankdata(x)[y].mean()-(y.sum()+1)/2)/(~y).sum()
def diagnose(b,e,group):
 rows=[]
 for (k,p),a in e[e.eligible==1].groupby(['graph','pol']):
  for w,ee in [('all',a),('first',a[a.repeat==0]),('score',a[a.tick>=200000])]:
   y=ee.sep.astype(bool);s=ee.act.astype(bool)
   for rule,act in [('issued',s),('speed',ee.av>1e-5)]:
    if rule=='speed' and p not in ['H','O']:continue
    rows.append([group,k,p,w,rule,len(y),sum(y),sum(act),sum(act&y),sum(act&~y),sum(~act&y),sum(~act&~y),act[y].mean(),act[~y].mean(),y[act].mean(),(act==y).mean(),auc(y,ee.av),auc(y,ee.ax),auc(y,ee.ax*ee.av)])
 return pd.DataFrame(rows,columns='batch graph pol span rule opportunities separated commands TP FP FN TN recall FPR ppv accuracy aucV aucX aucXV'.split())
def boot(x,rng):
 n=len(x);y=[]
 for i in range(30):
  ind=rng.integers(0,n,size=(1000,n))
  y.append(x[ind].mean(axis=1))
 return np.concatenate(y,axis=0)
def contrasts(family,groups,rng):
 labels=[];bs=[];emp=[];sgns=[]
 for graph,q,prs in groups:
  data=np.column_stack([q[a]-q[b] for a,b in prs])
  labels.extend([[family,graph,a,b,len(q)] for a,b in prs])
  emp.extend(data.mean(axis=0))
  sgns.extend(np.column_stack([(data>0).sum(axis=0),(data==0).sum(axis=0)]))
  bs.append(boot(data,rng))
 z=np.hstack(bs);x=np.array(emp);sd=z.std(axis=0,ddof=1)
 crit=np.quantile(np.abs((z-x)/np.where(sd>1.e-12,sd,1.)).max(axis=1),.95)
 sol=pd.DataFrame(labels,columns=['family','graph','lhs','rhs','n'])
 sol['mean']=x;sol['lo']=x-crit*sd;sol['hi']=x+crit*sd
 sol['p025'],sol['p975']=np.quantile(z,[.025,.975],axis=0)
 sol['se']=sd;sol['wins'],sol['ties']=np.asarray(sgns).T
 if family=='confirm':
  result=[]
  for i,d in [(1,6),(2,7)]:
   result.append([sol.rhs[i],x[i]/x[d],*np.quantile(z[:,i]/z[:,d],[.025,.975]),(z[:,d]<=0).sum()])
  save(pd.DataFrame(result,columns='base retention p025 p975 nonpositive_denominators'.split()),'fractions')
 return sol
def agreement(e,q,k):
 d=e.query("pol=='O' and eligible==1")
 a=d[d.sep==0].groupby('seed').av.max().reindex(q.index,fill_value=0)
 b=d[d.sep==1].groupby('seed').av.min().reindex(q.index,fill_value=np.inf)
 z=(a<=1e-5)&(b>1e-5)
 first=d[(d.av>1e-5)!=(d.sep==1)].groupby('seed').tick.min().reindex(q.index,fill_value=np.inf)
 assert (np.isinf(first)==z).all()
 # Count differences in chronological commands, even before scoring.
 u=e[e.pol=='O'];v=e[e.pol=='S']
 cols=['tick','edge','act']
 for seed in q.index:
  t=u.loc[u.seed==seed,cols].to_numpy();r=v.loc[v.seed==seed,cols].to_numpy()
  assert np.array_equal(t,r)==z[seed]
  if not z[seed]:
   j=np.where(t[:min(len(t),len(r)),2]!=r[:min(len(t),len(r)),2])[0][0]
   assert t[j,0]==r[j,0]==first[seed]
 loss=(q.S-q.O).abs()
 N=128 if k=='eight' else 64
 bound=(1-1/N)*np.clip((500000-first)/300000,0,1)*100
 assert (loss<=bound+1e-10).all()
 return pd.DataFrame(dict(graph=k,seed=q.index,U=a,V=b,possible=a<b,actual=z,first_tick=first,absDifference=loss,bound=bound)).reset_index(drop=True)
def qtable(b,k):return b[b.graph==k].pivot(index='seed',columns='pol',values='Q')*100
def main():
 audit()
 rng=np.random.default_rng(240317)
 stats=[];diagnostics=[];history=[];items=[];pairs=[]
 for group,tags in [('pilot',['pilot']),('initial',['primary','extra']),('confirm',['final']),('transfer',['transfer','general'])]:
  b,e=readset(tags);b['batch']=group
  items.append(b)
  ds=diagnose(b,e,group);diagnostics.append(ds)
  if group=='pilot': continue
  if group in ('initial','confirm'):
   q=qtable(b,'four')
   history.append(agreement(e,q,'four').assign(batch=group))
   if group=='initial':
    assert len(q)==192
    prs=[('S','O'),('S','C'),('S','H'),('O','C')]
    pairs.append(contrasts('first',[('four',q,prs)],rng))
    prs=[(k,'C') for k in ['H','low','high','phase','product','lag40','lag160','rand']]+[('S','rand')]
    pairs.append(contrasts('secondary',[('four',q,prs)],rng))
   else:
    assert len(q)==512
    prs=[('short',a) for a in ['O','C','H','S','one','yoked']]+[('O','C'),('O','H')]
    pairs.append(contrasts('confirm',[('four',q,prs)],rng))
    pairs.append(contrasts('other',[('four',q,[(a,r) for a in ['S','one','yoked'] for r in ['C','O']])],rng))
    # Compare single-test rules on exactly the same states of O.
    c=e[(e.pol=='O')&(e.eligible==1)].copy()
    c['instant']=c.av>1e-5
    c['stable']=c.instant&((c.v-c.v40).abs()<=.1*c.av)&(c.age>=100)
    c['ratio']=(c.v-c.v40).abs()/np.maximum(c.av,1.e-25)
    save(c[['seed','tick','edge','x','v','v40','sep','instant','stable','ratio']],'states')
    for a in ['instant','stable']:
     x=c.sep==1;g=c[a]
     print(a,'observed',len(c),sum(x),'TP, FP, FN, TN',sum(x&g),sum(~x&g),sum(x&~g),sum(~x&~g),'TPR,FPR,PPV',g[x].mean(),g[~x].mean(),x[g].mean())
  else:
   fam=[]
   for graph in sorted(b.graph.unique()):
    q=qtable(b,graph)
    assert len(q)==64 and not q.isna().any().any()
    fam.append((graph,q,[('short','O'),('short','C')]))
    history.append(agreement(e[e.graph==graph],q,graph).assign(batch=group))
   pairs.append(contrasts('transfer',fam,rng))
 scores=pd.concat(items);save(scores,'scores')
 levels=scores.groupby(['batch','graph','pol']).agg(n=('Q','size'),Q=('Q','mean'),cuts=('opens','mean'),commands=('commands','mean'),checks=('checks','mean')).reset_index()
 save(levels,'levels');save(pd.concat(diagnostics),'diagnosis')
 eff=pd.concat(pairs);save(eff,'effects')
 his=pd.concat(history);save(his,'history')
 save(his.groupby(['batch','graph'])[['actual','possible','absDifference','bound']].mean().reset_index(),'agreement')
 print(eff[['family','graph','lhs','rhs','mean','lo','hi','p025','p975']].round(3).to_string(index=False))
if __name__=='__main__':main()
