"""Rebuild all manuscript plots using predictions, event histories and paired estimates."""
import matplotlib as mpl
mpl.use('Agg')
import pandas as pd,numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
from matplotlib.ticker import MultipleLocator
import os
os.chdir(Path(__file__).resolve().parent)
Path('figures').mkdir(exist_ok=True)
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.labelsize':10.5,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#a1aeb5','axes.labelcolor':'#213d51','text.color':'#213d51','axes.titlecolor':'#142f48','axes.titlesize':11.4,'axes.titleweight':'bold','xtick.color':'#375365','ytick.color':'#375365','xtick.labelsize':9,'ytick.labelsize':9,'xtick.major.size':3,'ytick.major.size':3,'pdf.fonttype':42,'axes.axisbelow':True,'legend.frameon':False,'legend.fontsize':9,'mathtext.fontset':'dejavusans','savefig.bbox':'tight'})
blue='#255E94';teal='#008474';red='#c05229';gray='#526b81';dk='#142f48';sand='#faeedb'
def save(k):
 plt.savefig('figures/Figure_'+str(k)+'.pdf',pad_inches=.04,metadata={'CreationDate':None});plt.close()
def head(ax,label,title):
 ax.set_title(label+'   '+title,loc='left',pad=11)
 ax.grid(axis='y',color='#e0e6ec',lw=.7)
def hzero(ax):ax.axhline(0,color='#78909c',lw=.8,zorder=1)
def relax(t,V,M):
 d=np.sqrt(M*M-V*V);z=V/(M+d);r=(1-z)/(1-1/z)*np.exp(-d*t)
 return 2*np.arctan((z-r/z)/(1-r))
fig,(a,b)=plt.subplots(1,2,figsize=(8.3,3.02),gridspec_kw={'width_ratios':[1.17,1]});fig.subplots_adjust(wspace=.35)
data=pd.read_csv('local/repeat.csv').query("a==1")
e=data.loc[data.y==.53].iloc[0]
u=.032;r=.00032;h=np.pi/2;B0=(h-e.x)/u
t=np.linspace(0,e.B,4201)
s=(t-B0)%e.period
x=np.where(t<B0,e.x+u*t,relax(np.minimum(s,e.wait),u,2)+u*np.maximum(s-e.wait,0))
y=np.where(t<e.A,e.y+r*t+.5*(x-e.x),relax(np.maximum(t-e.A,0),e.v,2))
head(a,'a','Phase across the original gap')
a.plot(t,y,color=teal,lw=1.65,label='Repeated release')
a.plot(t,e.y+r*t,color=red,lw=1.5,label='Protection',ls='--')
a.axhline(h,color=dk,ls=':',lw=.95)
a.scatter(e.A,h,s=22,c=teal,zorder=5);a.set(xlim=(0,895),xticks=[0,200,400,600,800],ylim=(0,1.82),yticks=[0,.5,1,np.pi/2],yticklabels=['0','0.5','1.0',r'$h=\pi/2$'],xlabel='Time since the first release')
a.text(21,1.646,'Return threshold',fontsize=9);a.legend(ncol=2,loc='lower center',columnspacing=.8,handlelength=1.5)
head(b,'b','Net change over 1,150 time units')
hzero(b);z=h-e.v/u*(h-e.x)
b.axvline(z,ls='--',color=red,lw=1)
b.plot(data.y,data.pred*100,lw=1.45,color=teal,label='Return calculation')
b.scatter(data.y,100*data.gain,s=8,facecolor='white',edgecolor=blue,lw=.6,label='Hybrid simulation',zorder=3)
b.set(xlim=(0,1.12),ylim=(-18,47),xlabel=r'Initial phase difference $y_0$',ylabel=r'$\Delta\overline{Q}$ (pp)')
b.text(z+.02,-13,r'$y_*$',color=red);b.legend(loc='upper left',handlelength=1.5)
save(1)
fig,(a,b)=plt.subplots(1,2,figsize=(8.3,3.22),gridspec_kw={'width_ratios':[1,1.15]});fig.subplots_adjust(wspace=.57)
d=pd.read_csv('trip/decisions.csv');d=d.loc[d.complete]
head(a,'a','Time to the first return')
for k,col,name in [('delayC',red,'Protect'),('delayA',teal,'Accelerate')]:
 z=np.sort(np.minimum(d[k].values,18000))
 a.step(np.r_[0,z,18000],np.r_[1,1-np.arange(1,len(z)+1)/len(z),0],where='post',color=col,lw=2,label=name)
a.set(xlim=(0,18000),ylim=(-.015,1.025),xlabel='Time after the decision',ylabel='Fraction still open',xticks=[0,6000,12000,18000],xticklabels=['0','6,000','12,000','18,000'])
a.legend(loc='upper right',borderpad=.1)
head(b,'b','Contribution to the policy gain')
de=pd.read_csv('trip/effects.csv').set_index('metric')
b.axvline(0,lw=1,c=gray,ymax=.86)
for off,p,col,name,mk in [(0.145,'first_',teal,'First 18,000','o'),(-.145,'late_',red,'Later','s')]:
 for j,k in enumerate(['gain','route','rest','limited']):
  v=de.loc[p+k];m=v.estimate
  b.errorbar(m,3-j+off,xerr=[[m-v.simlo],[v.simhi-m]],color=col,fmt=mk,ms=5,capsize=2,lw=1.25,label=name if j==0 else None)
b.set(yticks=[3,2,1,0],yticklabels=['Net gain','A − W','W − C','A − L'],ylim=(-.49,4.14),xlabel='Summed contribution (pp)',xlim=(-8.5,10.15),xticks=[-8,-4,0,4,8])
b.legend(loc='upper center',ncol=2,columnspacing=.75,handlelength=1.5,borderpad=.05)
save(2)
fig,aa=plt.subplots(1,3,figsize=(8.4,3.06),sharey=True);fig.subplots_adjust(wspace=.15,bottom=.2)
d=pd.read_csv('net/bracket_effects.csv')
for a,j,k,name in zip(aa,'abc',['path','tree','bypass'],['Path','Three-arm tree','Tree with bypass']):
 head(a,j,name)
 hzero(a)
 a.axvspan(.25,.5,color='#ebf3f0',zorder=0)
 a.plot([0,1],[-2.21,4.91],ls='--',lw=1.2,color=gray,label='Linear forecast')
 g=d[d.graph==k]
 for l,row in g.iterrows():
  m=row.estimate;a.errorbar(row.lam,m,yerr=[[m-row.sim_lo],[row.sim_hi-m]],color=teal if m>0 else red,lw=1.2,capsize=2,fmt='o',ms=4.8,zorder=4)
 a.set(xticks=[0,.25,.5,1],xticklabels=['0','0.25','0.5','1'],xlim=(-.08,1.09),ylim=(-5.9,8.3))
aa[0].set_ylabel('H minus C (pp)');aa[1].set_xlabel(r'Weight of phase in recovery, $\lambda$')
aa[0].legend(loc='upper left',borderpad=.0)
save(3)

fig,(a,b)=plt.subplots(1,2,figsize=(8.3,3.16),gridspec_kw={'width_ratios':[1,1.12]});fig.subplots_adjust(wspace=.48)
head(a,'a','One gap, two outcomes')
for z in a.spines.values():z.set_visible(False)
a.axis("off")
for off,br,label in [(3.88,False,'An alternate route remains'),(.24,True,'The endpoints are separated')]:
 for j in range(4):
  u=np.arange(16)*np.pi/8
  xx=j*2.48+np.cos(u);yy=off+np.sin(u)
  for i in range(16):
   j0=(i+1)%16
   if j==1 and (i==4 or (br and i==12)):
    a.plot([xx[i],xx[j0]],[yy[i],yy[j0]],lw=1.65,color=red,ls=':',zorder=3)
   else:a.plot([xx[i],xx[j0]],[yy[i],yy[j0]],lw=1.3,color=teal if br and (j==0 or (j==1 and 4<i<12)) else blue)
  a.scatter(xx,yy,s=6,c=dk,zorder=4)
  if j<3:a.plot([2.48*j+1,2.48*(j+1)-1],[off,off],color=dk,lw=1.4)
  if j==1:
   a.scatter(xx[[4,5]],yy[[4,5]],s=22,color=red,edgecolor='white',lw=.6,zorder=6)
 a.text(3.7,off-1.78,label,ha='center',fontsize=9.6)
a.set(xlim=(-1.35,8.78),ylim=(-2,5.65));a.set_aspect('equal',adjustable='box')
head(b,'b','Independent test on 96 starts')
bb=pd.read_csv('confirm/effects.csv').set_index('label')
b.axvline(0,c=gray,lw=.8)
for j,k in enumerate(['detour','H','thinning','disconnected']):
 v=bb.loc[k+' minus C'];m=v.estimate
 b.errorbar(m,j,xerr=[[m-v.sim_lo],[v.sim_hi-m]],color=teal if j==3 else (red if j==0 else blue),capsize=3,fmt="o",lw=1.45,ms=5.4)
b.set(yticks=range(4),yticklabels=['Detour only','All eligible','Random','Separated only'],ylim=(-.58,3.56),xlabel='Gain over protection (pp)',xticks=[-2,-1,0,1,2,3],xlim=(-2.8,3.38))
save(4)

# Fifth figure. Thresholds are swept on one common set of phase-eligible records.
state=pd.read_csv('sensor/states.csv')
yy=state.sep.to_numpy().astype(bool)
xv=abs(state.v.to_numpy())
def sweep(values,ok):
 keys=np.unique(values[ok])
 def C(which):
  x=np.sort(values[ok&which])
  return np.r_[0,np.searchsorted(x,keys,side='right')]/which.sum()
 return C(~yy),C(yy)
fig,(a,b)=plt.subplots(1,2,figsize=(8.6,3.26),gridspec_kw={'width_ratios':[1.05,1]})
fig.subplots_adjust(wspace=.7,bottom=.20,top=.86)
head(a,'a','Common review states')
for values,flag,col,name,line in [(-abs(state.x.to_numpy()),np.ones(len(yy),bool),gray,'Phase magnitude',':'),(-xv,np.ones(len(yy),bool),blue,'Speed magnitude','--'),(state.ratio.to_numpy(),(xv>1e-5),teal,'Two readings','-')]:
 fpr,tpr=sweep(values,flag)
 a.plot(fpr,tpr,lw=1.65,ls=line,color=col,label=name)
for key,label,col,dx,dy in [('instant','S',blue,6,-14),('stable','D2',teal,6,-12)]:
 act=state[key].to_numpy()
 xx=act[~yy].mean();yy1=act[yy].mean()
 a.scatter([xx],[yy1],s=42,color=col,edgecolor='white',lw=.8,zorder=5)
 a.annotate(label,(xx,yy1),xytext=(dx,dy),textcoords='offset points',color=col,fontweight='bold')
a.set(xlim=(-.014,1.014),ylim=(-.012,1.04),xlabel='False positive rate',ylabel='True positive rate',xticks=[0,.25,.5,.75,1],xticklabels=['0','.25','.5','.75','1'])
a.legend(loc='lower right',fontsize=9.0,borderpad=.05)
h=pd.read_csv('sensor/plot_effects.csv').set_index('lhs')
head(b,'b','Mean policy differences')
b.axvspan(-.5,.5,color='#e3f2ef',zorder=0);b.axvline(0,c=gray,lw=1)
for i,k in enumerate(['H','C','yoked','S','one','short']):
 v=h.loc[k];m=v['mean']
 b.errorbar(m,i,xerr=[[m-v.lo],[v.hi-m]],fmt='o',capsize=2.2,lw=1.5,ms=5.6,c=teal if i>3 else (blue if i==3 else gray))
b.set(xlim=(-3.88,.67),xticks=[-3,-2,-1,0],ylim=(-.56,5.56),yticks=range(6),yticklabels=['Phase H','Protect C','Random Y','Speed S','Two readings D2','Retries R'],xlabel='Difference from O (pp)')
save(5)
