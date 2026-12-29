import numpy as np
def graph(kind):
    assert kind=='modules'
    links=[(a+k,a+(k+1)%length) for a,length in [(0,21),(21,22),(43,21)] for k in range(length)]
    return np.asarray(links+[(10,21),(32,43)],np.int32)
def start(kind,seed):
    g=graph(kind)
    rng=np.random.default_rng([39281,64,seed])
    w=.018*rng.standard_normal(64)
    p=rng.uniform(-np.pi,np.pi,64)
    x=(p[g[:,1]]-p[g[:,0]]+np.pi)%(2*np.pi)-np.pi
    return g,x,w[g[:,1]]-w[g[:,0]]

