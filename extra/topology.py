import numpy as np
def graph(kind):
    assert kind=='modules'
    return np.asarray([(16*j+k,16*j+(k+1)%16) for j in range(4) for k in range(16)] + [(16*j+8,16*(j+1)) for j in range(3)],np.int32)
def start(kind,seed):
    g=graph(kind)
    rng=np.random.default_rng([39281,64,seed])
    w=.018*rng.standard_normal(64)
    p=rng.uniform(-np.pi,np.pi,64)
    x=(p[g[:,1]]-p[g[:,0]]+np.pi)%(2*np.pi)-np.pi
    return g,x,w[g[:,1]]-w[g[:,0]]

