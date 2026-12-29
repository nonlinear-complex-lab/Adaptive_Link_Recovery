from pathlib import Path
import os,numpy as np,pandas as pd
os.chdir(Path(__file__).resolve().parent)
rows=[]
for name in sorted(Path("raw").glob("*_C.npz")):
 _,n,s,_=name.stem.split('_');n=int(n)
 C,H=[np.load(str(name).replace('_C.npz','_'+p+'.npz'))['out'][4:,0].mean()*n for p in ('C','H2')]
 rows.append((n,int(s),C,H,H-C))
df=pd.DataFrame(rows,columns='N label C H gain'.split())
assert len(df)==68
df.to_csv("paired.csv",index=False)
rng=np.random.default_rng(163849)
out=[];boots=[]
for n,g in df.groupby('N'):
 x=g.gain.to_numpy();m=x.mean();out.append([n,len(x),sum(x>0),g.C.mean(),g.H.mean(),m,100*m/g.C.mean()])
 boots.append(rng.choice(x,(30000,len(g))).mean(axis=1)-m)
a=np.array(boots);se=a.std(axis=1,ddof=1);mult=np.quantile(abs(a/se[:,None]).max(axis=0),.95)
d=pd.DataFrame(out,columns='N count wins C H gain pct'.split());d['lo']=d.gain-se*mult;d['hi']=d.gain+se*mult
d.to_csv('fixed.csv',index=False);print(d.to_string(index=False))
