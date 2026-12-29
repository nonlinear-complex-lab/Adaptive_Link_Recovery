"""Repeated openings: an independent threshold calculation and a direct 3-state hybrid RK4 test."""
from predict import cases,h,u,r
from math import *
from scipy.integrate import quad
from scipy.optimize import brentq
import pandas as pd, numpy as np
import ctypes as ct
dynamics=ct.CDLL('./repeat.so').repeat
dynamics.argtypes=[ct.c_int]*3+[ct.c_double]*7+[np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')]
dynamics.restype=None
def angle(t,V,M):
 # tan(x/2) solves z' = V(1+z^2)/2 - M z
 disc=sqrt(M*M-V*V)
 lo=V/(M+disc);hi=1/lo
 ratio=(1-lo)/(1-hi)*exp(-disc*t)
 return 2*atan((lo-hi*ratio)/(1-ratio))
T=1150.
rows=[]
for a,b,c in cases:
 q=a/(a+b);p=c/(b+c);v=q*u+r;w=u-p*v
 L=1/a+1/b;M=1/b+1/c
 x=asin(u/L);t0=(h-x)/u
 def F(t):
  z=angle(t,u,L)
  return max((cos(z)-cos(.09))/(2-cos(z)-cos(.09)),0.)
 enter=brentq(lambda t:angle(t,u,L)-.09,0,100)
 wait=brentq(lambda z:quad(F,enter,z,epsabs=1e-11)[0]-4500/128.25,enter,1000.)
 xd=angle(wait,u,L)
 period=wait+(h-xd)/u
 for i in range(1,111):
  y=i/100
  assert y+r*(T+wait)+q*(xd-x)<h
  gate=(h-y-q*(h-x))/r
  n=max(0,ceil((gate-t0)/period));peak=t0+n*period
  A=peak-r*(peak-gate)/v
  if A<T:
   start=0 if n==0 else peak-(h-xd)/u
   assert start<=A
   # Last release. Original returns first, XY closes by root-finding.
   xa=h-u*(peak-A)
   def root(t):return xa+w*t+p*(angle(t,v,M)-h)-h
   B=A+brentq(root,0,1e4)
   B=min(B,T)
   E=B-n*wait
  else:
   A=B=T
   E=min(t0,T)
   if T>t0:
    k=floor((T-t0)/period)
    E+=k*(period-wait)+max(0,T-t0-k*period-wait)
  pred=2*(b*c*(T-A)+a*c*(T-B)-a*b*E)/((a+b+c)**2*T)
  outcomes=[]
  for dt in [.04,.02]:
   out=np.zeros(4)
   dynamics(a,b,c,u,v,x,y,T,dt,h,out)
   outcomes.extend(out)
  rows.append([a,b,c,x,y,v,wait,period,n,gate,A,B,E,pred,*outcomes])
df=pd.DataFrame(rows,columns='a b c x y v wait period n gate A B E pred gain0 ta0 tb0 visits0 gain ta tb visits'.split())
df.to_csv('repeat.csv',index=False)
print('agreement',sum(np.sign(df.pred)==np.sign(df.gain)),len(df),'maxerror',max(abs(df.pred-df.gain)),max(abs(df.gain0-df.gain)))
print('wins after a failed pulse',((df.gain>0)&(df.n>0)).sum(),(df.gain>0).sum())
print(pd.crosstab(df.n>0,df.gain>0))
print(df.loc[(df.gain>0)&(df.n>=5)].iloc[::25].to_string(index=False)[:400])
