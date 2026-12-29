"""Time zero shared phases and frequency information only. Generate this file before running the ODE."""
from pathlib import Path
import math,numpy as np,pandas as pd
from math import sin,asin,pi,sqrt,exp
from itertools import combinations
h=pi/2; T=480.; u=.032; r=.00032
cases=[(1,1,1),(2,3,4),(3,2,3),(4,4,4),(4,2,4),(2,4,4),(3,4,2)]
def edges(kind,m):
 if kind=='clique':return list(combinations(range(m),2))
 if kind=='star':return [(0,j) for j in range(1,m)]
 return [(j-1,j) for j in range(1,m)]
def state(i,a,b,c,kind,K):
 rng=np.random.default_rng([2912,i,a,b,c])
 init=[];drives=[];bounds=[];links=[]
 base=0
 for s,m in enumerate([a,b,c]):
  t=rng.uniform(-.002,.002,m); t-=t.mean()
  z=rng.uniform(-.002,.002,m); z-=z.mean()
  init.extend(t);drives.extend(z)
  e=edges(kind,m)
  links.extend([(j+base,k+base) for j,k in e]);base+=m
  if m==1: bounds.append(0.);continue
  E=np.eye(m);d=np.array([E[j]-E[k] for j,k in e]);lam=np.linalg.eigvalsh(d.T@d)[1]
  g=sqrt(1.-1/m);F=np.linalg.norm(z)+[1,2,1][s]*g
  eta=F*sqrt(2)/(K*lam)
  # Strict inward point of energy bound. Beyond the sector, abstain.
  if eta>=.999999: bounds.append(10.);continue
  rad=max(np.linalg.norm(t),asin(eta)/sqrt(2))+1e-7
  bounds.append(g*rad if rad*sqrt(2)<pi/2 else 10.)
 return np.array(init),np.array(drives),np.array(links,dtype=np.int32).reshape(-1,2),bounds
def call(a,b,c,y,errors):
 q=a/(a+b);p=c/(b+c);L=1/a+1/b;v=q*u+r;w=u-p*v
 x=asin(u/L);psi=asin(v/(1/b+1/c));J=a*b/((a+b)*c)
 ex=errors[0]+errors[1];ey=errors[1]+errors[2]
 def result(pred):return [x,v,ex,ey,h-v*(h-x)/u,pred]
 if max(ex,ey)>=h/3 or 2*ex>=h-x or x+2*ex>=h or psi+2*ey>=h or y+r*T+q*ex+ey>=h or y-q*ex-ey<=-h or x-ex<=-h or w<=0:return result(0)
 A1=(h-y+ey)/v;A0=(h-y-ey)/v;B1=(h-x+ex)/u;B0=(h-x-ex)/u
 if A1<B0 and A1<T:
  U=max(A1,(h-x+ex+p*(y-psi+ey))/w)
  if U*(1+J)<T:return result(1)
 if B1<A0 and B1<T:
  m=L*(1-sin(x))/(h-x)
  if y+r*T+q*(3*ex+(h-x-2*ex)*exp(-m*(T-B1)))+ey<h:return result(-1)
 return result(0)
def generate():
 rows=[]
 for a,b,c in cases:
  for kind in (['line'] if a==1 else ['line','star','clique']):
   for K in ([1] if a==1 else [1,16]):
    for i in range(2):
     ini,om,links,eps=state(i,a,b,c,kind,K)
     for y in np.arange(1,68,dtype=float)*.02:
      ans=call(a,b,c,y,eps);rl=call(a,b,c,y,[0.]*3)[-1]
      rows.append([a,b,c,kind,K,i,y,*ans,rl])
 df=pd.DataFrame(rows,columns='a b c geometry K seed y x v ex ey boundary cert rigid'.split())
 return df
if __name__=='__main__':
 df=generate()
 print(df.groupby(['geometry','K','cert']).size());print(df.groupby(['a','b','c','rigid']).size())
 df.to_csv('predictions.csv',index=False)

