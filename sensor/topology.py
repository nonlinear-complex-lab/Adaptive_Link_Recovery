import numpy as np
def graph(kind):
 if kind=='path':
    edges=[(i,i+1) for i in range(63)]
 elif kind=='bypass':
    edges=[(i,i+1) for i in range(42)]+[(21,43)]+[(i,i+1) for i in range(43,63)]+[(42,0)]
 else:
    sizes={'three':[21,22,21],'four':[16]*4,'long':[32]*2,'eight':[16]*8,'twin':[64]*2,'ring':[64],'small':[8]*8}[kind]
    st=np.cumsum([0]+sizes)[:-1]
    edges=[(s+j,s+(j+1)%l) for s,l in zip(st,sizes) for j in range(l)]
    edges+=[(s+l//2,s+l) for s,l in zip(st[:-1],sizes)]
 return np.ascontiguousarray(edges,np.int32)
def start(kind,label):
 e=graph(kind);n=int(e.max()+1)
 g=np.random.default_rng([39281,n,label])
 w=g.standard_normal(n)*.018;p=g.uniform(-np.pi,np.pi,n)
 a,b=e.T
 return e,(p[b]-p[a]+np.pi)%(2*np.pi)-np.pi,w[b]-w[a]
