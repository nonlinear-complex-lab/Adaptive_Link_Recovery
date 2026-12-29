from predict import *
import ctypes as ct,sys
from multiprocessing import Pool
lib=ct.CDLL('./episode.so').integrate
F=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')
I=np.ctypeslib.ndpointer(np.int32,flags='C_CONTIGUOUS')
lib.argtypes=[ct.c_int]*4+[I,ct.c_double,F,F,ct.c_double,ct.c_double,ct.c_int,F];lib.restype=ct.c_double
def simulate(line):
 idx,a,b,c,kind,K,i,y,x,v,ex,ey,z,cert,rigid=line
 ini,om,E,err=state(i,a,b,c,kind,K)
 ini[:a]-=x;ini[a+b:]-=y
 om[:a]-=u;om[a+b:]-=v
 dt=.1 if K==1 else .03
 out=np.empty(2);store=[]
 for step in (dt,dt/2):
  C=lib(a,b,c,len(E),E,K,om,ini,T,step,0,out);tc=out[0]
  A=lib(a,b,c,len(E),E,K,om,ini,T,step,1,out);ta,tb=out
  g=A-C
  test=2*(b*c*(tc-ta)+a*c*(tc-max(ta,tb))-a*b*tb)/((a+b+c)**2*T)
  assert abs(g-test)<2.e-10
  store.extend([tc,ta,tb,g])
 return store
if __name__=='__main__':
 df=pd.read_csv('predictions.csv',float_precision='round_trip')
 # Cases with one site per block are deterministic. Use a single copy.
 df=df[(df.a>1)|(df.seed==0)].reset_index(drop=True)
 with Pool(int(sys.argv[1]) if len(sys.argv)>1 else 1) as pool:
  z=pool.map(simulate,df.itertuples(name=None),chunksize=15)
 df[['tc0','ta0','tb0','gain0','tc','ta','tb','gain']]=np.array(z)
 df['pos']=np.sign(df.gain).astype(int)
 df['correct']=df.pos==df.rigid
 df['covered']=df.cert!=0
 df['violation']=(df.cert!=0)&(df.cert!=df.pos)
 df['cross']=df.ta<df.tb
 df['unstable']=df.pos!=np.sign(df.gain0)
 df['change']=abs(df.gain-df.gain0)
 df['singleton']=df.a==1
 df.to_csv('validated.csv',index=False)
 q=df.groupby(['singleton','K','geometry']).agg(cases=('pos','size'),positive=('pos',lambda x:(x==1).sum()),correct=('correct','sum'),covered=('covered','sum'),violations=('violation','sum'),flips=('unstable','sum'),maxchange=('change','max'))
 print(q.to_string());q.to_csv('validation.csv')
 print(pd.crosstab([df.K,df.cross],df.pos));print(pd.crosstab(df.cert,df.pos))

