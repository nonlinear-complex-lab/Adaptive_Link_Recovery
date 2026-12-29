"""Exact finite-policy sums and paired uncertainty across *whole* initial starts."""
from pathlib import Path
import numpy as np
import pandas as pd
import warnings
warnings.filterwarnings("ignore",category=pd.errors.PerformanceWarning)
from scipy.stats import t
import os,sys
os.chdir(Path(__file__).resolve().parent)
dt=.4; TOP=500000; START=200000; P=45000
NBOOT=30000
preview='--preview' in sys.argv
def save(d,name):
 if not preview:d.to_csv(name+'.csv',index=False)
def currents():
 chains=[];marks=[]
 for label in range(277000,277032):
  for n in [64,128]:
   p=Path('raw')/f'{n}_{label}_{dt}.npz'
   if preview and not p.exists():continue
   a=np.load(p)
   s=a['summary'];r=a['rows']
   assert s[2]==len(r)
   unit=100./((TOP-START)*n*n)
   assert np.isclose(s[7],unit)
   rec=dict(N=n,label=label,H=s[0]*unit,C=s[1]*unit,K=len(r))
   e=pd.DataFrame(r,columns='j tick site angle C A W L tC tA tW thit xW nC nA nW nL xL hitW hitL'.split())
   if len(e):
    assert e.C.iloc[0]==s[1] and e.A.iloc[-1]==s[0] and np.all(e.C.to_numpy()[1:]==e.A.to_numpy()[:-1])
   else:assert s[0]==s[1]
   assert (e.tC==e.tW).all() and (e.angle.abs()<np.pi/4).all()
   assert np.array_equal(np.where((e.tC<0)|(e.tA<=e.tC),e.tA,-1),e.thit)
   e['N']=n;e['label']=label
   e['tc']=e.tC.where(e.tC>=0,TOP)
   e['ta']=e.tA.where(e.tA>=0,TOP)
   e['saved']=(e.tc-e.ta)*dt
   e['earlier']=(e.tA>=0)&((e.tA<e.tC)|(e.tC<0))
   e['later']=(e.tC>=0)&((e.tA>e.tC)|(e.tA<0))
   e['equal']=~(e.earlier|e.later)
   e['during']=e.tick>=START
   e['complete']=e.tick<=TOP-P
   e['delayA']=(e.ta-e.tick)*dt
   e['delayC']=(e.tc-e.tick)*dt
   e['delayL']=np.minimum(e.delayA,e.delayC)
   e['dose_extra']=e.delayC-e.delayL
   e['dose_reduced']=e.delayA-e.delayL
   e['gain']=(e.A-e.C)*unit
   e['route']=(e.A-e.W)*unit
   e['rest']=(e.W-e.C)*unit
   e['limited']=(e.A-e.L)*unit
   e['rest_limited']=(e.L-e.C)*unit
   e['dose']=(e.L-e.W)*unit
   assert np.allclose(e[['route','rest','dose','gain']].sum(),s[3:7])
   assert np.allclose(e.loc[e.equal,'route'],0)
   assert np.allclose(e.loc[~e.earlier,'dose'],0)
   q=Path('bands')/p.name
   if q.exists():
    b=np.load(q);v=b['rows']
    assert s[0]==b['summary'][0] and np.allclose(r[:,:4],v[:,:4])
    for idx,key in enumerate('C A W L'.split()):
     e['evt_'+key]=v[:,4+idx]
     e['first_'+key]=v[:,8+idx]
    for idx,key in enumerate('C A W'.split()):
     tick=e['t'+key]
     assert np.array_equal(v[:,12+idx],np.where(tick<=e.tick+P,tick,-1))
    for idx,key in enumerate('tHit nC nA nW nL first site closed tie chgC chgA chgW chgL Z chgZ xZ hitZ'.split()):
     e['evt_'+key]=v[:,15+idx]
    e['evt_close_source']=v[:,13];e['evt_close_side']=v[:,22]
    for key,x,y in [('gain','A','C'),('route','A','W'),('rest','W','C'),('limited','A','L'),('rest_limited','L','C'),('dose','L','W'),('reverse','Z','C'),('extra','A','Z')]:
     e['ev_'+key]=(e['evt_'+x]-e['evt_'+y])*100./(n**2*P)
     if key not in ('reverse','extra'):
      e['first_'+key]=(e['first_'+x]-e['first_'+y])*unit
      e['late_'+key]=e[key]-e['first_'+key]
    e['ev_time_average']=(e.ev_route+e.ev_reverse)/2
    e['ev_action_average']=(e.ev_rest+e.ev_extra)/2
    e['ev_interaction']=e.ev_route-e.ev_reverse
    assert np.allclose(e.ev_time_average+e.ev_action_average,e.ev_gain)
    assert np.allclose(e.loc[e.tick>=TOP-P,'late_gain'],0)
    e['closed_both']=(e.evt_close_source>=0)&(e.evt_close_side>=0)
    e['first_source']=e.closed_both & (e.evt_close_source<e.evt_close_side)
    e['first_side']=e.closed_both & (e.evt_close_side<e.evt_close_source)
    e['tie']=e.closed_both & (e.evt_close_side==e.evt_close_source)
    e['isolated']=(e.closed_both & (e.evt_chgC==1) & (e.evt_chgA==3) & (e.evt_nA==1) & (e.tC>=0) & (e.tC<=e.tick+P))
    rec['bands']=True
    for w in ['first_','late_']:
     for key in effects:rec[w+key]=e[w+key].sum()
   else:rec['bands']=False
   for key in effects:rec[key]=e[key].sum()
   for cat,m in [('zero',e.nA==0),('one',e.nA==1),('many',e.nA>=2),('before',~e.during),('during',e.during),('earlier',e.earlier),('later',e.later),('equal',e.equal)]:
    rec[cat+'_count']=int(m.sum())
    for key in effects:rec[cat+'_'+key]=e.loc[m,key].sum()
   chains.append(rec);marks.append(e)
 return pd.DataFrame(chains),pd.concat(marks,ignore_index=True)
effects=['gain','route','rest','limited','rest_limited','dose']
ch,ev=currents()
if not preview:assert ch.bands.all() and len(ch)==64
save(ch,'chains');save(ev,'decisions')
print('chain means',ch.groupby('N')[['K','H','C',*effects]].mean().to_string())
print('eligible decisions',len(ev),'pooled across',len(ch),'paths')
print('average openings before focal closure',ev[['nC','nA','nW','nL']].mean().round(2).to_dict())
print('tally',ev[['earlier','later','equal']].sum().to_dict())
print('occasions W closed below h',((ev.tW>=0)&(ev.hitW==0)).sum(),'of',(ev.tW>=0).sum())
print('gain by # adjacent openings',ev.groupby(ev.nA.clip(upper=2))[effects].sum().div(len(ch)).round(3))
if 'first_gain' in ch:
 print('filtered by age',ch[['first_'+k for k in effects]+['late_'+k for k in effects]].mean().to_string())
 print('events',ev.loc[ev.complete & ev.during,['ev_'+k for k in effects+['reverse','extra']]].mean().to_string())
if preview:sys.exit(0)
# Every bootstrap replicates the complete start including all dependent marks.
rng=np.random.default_rng(271022)
ii=np.column_stack([rng.choice(np.flatnonzero(ch.N==n),size=(NBOOT,(ch.N==n).sum()),replace=True) for n in [64,128]])
out=[]
def intervals(family,keys,scores,den=None):
 scores=np.asarray(scores,dtype=float)
 val=scores.mean(axis=0);bs=scores[ii].mean(axis=1)
 if den is not None:
  den=np.asarray(den,dtype=float);val/=den.mean()
  bs/=den[ii].mean(axis=1)[:,None]
 sd=bs.std(axis=0,ddof=1)
 z=np.max(np.abs((bs-val)/np.where(sd>0,sd,1)),axis=1)
 crit=np.quantile(z,.95)
 for k,key in enumerate(keys):
  l,h=np.quantile(bs[:,k],[.025,.975])
  out.append(dict(family=family,metric=key,estimate=val[k],simlo=val[k]-crit*sd[k],simhi=val[k]+crit*sd[k],lo=l,hi=h,se=sd[k],critical=crit))
intervals('full',effects,ch[effects])
bands=[w+k for w in ['first_','late_'] for k in effects]
intervals('age',bands,ch[bands])
for family,cats in [('count',['zero','one','many']),('timing',['before','during']),('source',['earlier','later','equal'])]:
 keys=[m+'_'+k for m in cats for k in effects]
 intervals(family,keys,ch[keys])
for label,mask in [('complete',ev.complete),('scored',ev.complete&ev.during)]:
 keys=['ev_'+k for k in effects+['reverse','extra','time_average','action_average','interaction']]
 e=ev.loc[mask];grp=e.groupby(['N','label'])
 by=ch[['N','label']].merge(grp[keys].sum().reset_index(),how='left').merge(grp.size().rename('num').reset_index(),how='left').fillna(0)
 intervals(label,keys,by[keys],by.num)
 if label=="complete":
  intervals("eligible_starts",keys,by[keys].div(by.num.clip(lower=1),axis=0),(by.num>0).astype(float))
o=pd.DataFrame(out)
save(o,'effects')
print(o.loc[o.family.isin(['full','age','scored']),['family','metric','estimate','simlo','simhi']].round(3).to_string(index=False))
counts=[]
for lab,m in [('all',ev.j>0),('zero',ev.nA==0),('one',ev.nA==1),('many',ev.nA>=2),('earlier',ev.earlier),('later',ev.later),('equal',ev.equal),('scored',ev.during&ev.complete),('complete',ev.complete),('during',ev.during),('before',~ev.during)]:
 e=ev.loc[m]
 counts.append(dict(group=lab,count=len(e),**{k:e[k].mean() for k in ['delayA','delayC','delayL','saved','dose_extra','dose_reduced','nA','nC','nW','nL']},below_W=((e.tW>=0)&(e.hitW==0)).sum(),closed_W=(e.tW>=0).sum(),below_Z=((e.evt_close_source>=0)&(e.evt_hitZ==0)).sum(),closed_Z=(e.evt_close_source>=0).sum(),noA=(e.tA<0).sum(),noC=(e.tC<0).sum()))
save(pd.DataFrame(counts),'counts')
order=[]
for lab,m in [('complete',ev.complete),('scored',ev.complete&ev.during),('isolated',ev.complete&ev.isolated)]:
 for typ,b in [('any',ev.evt_nA>0),('zero',ev.evt_nA==0),('one',ev.evt_nA==1),('many',ev.evt_nA>=2),('any_unique_first',(ev.evt_nA>0)&(ev.evt_tie==0))]:
  e=ev.loc[m&b]
  order.append(dict(group=lab,number=typ,count=len(e),**{k:e[k].sum() for k in ['evt_tie','first_source','first_side','closed_both','tie','isolated']},source_only=((e.evt_close_source>=0)&(e.evt_close_side<0)).sum(),side_only=((e.evt_close_source<0)&(e.evt_close_side>=0)).sum(),neither=((e.evt_close_source<0)&(e.evt_close_side<0)).sum(),mean_gain=e.ev_gain.mean(),mean_route=e.ev_route.mean(),mean_rest=e.ev_rest.mean()))
save(pd.DataFrame(order),'order')
summary=[]
for label,mask in [('complete',ev.complete),('scored',ev.complete&ev.during)]:
 e=ev.loc[mask].copy()
 remC=np.where(e.tC.between(0,e.tick+P),e.tC-e.tick,P)*dt
 remA=np.where(e.tA.between(0,e.tick+P),e.tA-e.tick,P)*dt
 ret=(e.tC>=0)&(e.tC<=e.tick+P)
 eret=(e.tA>=0)&(e.tA<=e.tick+P)
 summary.append(dict(group=label,count=len(e),nStarts=e.groupby(['N','label']).ngroups,
                     restricted_C=remC.mean(),restricted_A=remA.mean(),median_saving=np.median(remC-remA),
                     earlier=(remA<remC).sum(),later=(remA>remC).sum(),equal=(remA==remC).sum(),
                     mean_nC=e.evt_nC.mean(),mean_nA=e.evt_nA.mean(),mean_nW=e.evt_nW.mean(),mean_nL=e.evt_nL.mean(),
                     closed_W=ret.sum(),below_W=(ret&(e.hitW==0)).sum(),
                     closed_Z=eret.sum(),below_Z=(eret&(e.evt_hitZ==0)).sum()))
save(pd.DataFrame(summary),'event_details')
