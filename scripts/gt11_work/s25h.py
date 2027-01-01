import numpy as np, scipy.sparse as sp, networkx as nx
from scipy.sparse.csgraph import connected_components
rg=np.random.default_rng(1);N=30000;k=4
def er(N,k):
    m=int(N*k/2);e=rg.integers(0,N,(m,2));e=e[e[:,0]!=e[:,1]];A=sp.coo_matrix((np.ones(len(e)),(e[:,0],e[:,1])),shape=(N,N)).tocsr();return A.maximum(A.T)
A=er(N,k);B=er(N,k)
def giant(Adj,alive):
    idx=np.flatnonzero(alive);S=Adj[idx][:,idx];nc,lab=connected_components(S,directed=False)
    out=np.zeros(Adj.shape[0],bool)
    if len(idx)==0:return out
    cnt=np.bincount(lab);out[idx[lab==cnt.argmax()]]=True;return out
def run(p,q,seed):
    r=np.random.default_rng(seed);perm=r.permutation(N);dep=r.random(N)<q  # node i of A depends on perm[i] of B if dep[i]
    alive_A=r.random(N)<p;alive_B=np.ones(N,bool)
    # fully dependent pairs: bidirectional
    for _ in range(200):
        gA=giant(A,alive_A);gB=giant(B,alive_B)
        newA=gA.copy();newB=gB.copy()
        # dependency: i in A needs perm[i] in B alive (giant) if dep[i]; and vice versa
        newA&=~(dep&~gB[perm]);inv=np.empty(N,int);inv[perm]=np.arange(N)
        newB&=~(dep[inv]&~gA[inv])
        if (newA==alive_A).all() and (newB==alive_B).all():break
        alive_A,alive_B=newA,newB
    return giant(A,alive_A).sum()/N
for q in (0.0,0.4,0.7,1.0):
    ps=np.linspace(0.2,0.9,36);vals=[run(p,q,3) for p in ps]
    vals=np.array(vals);pc=ps[np.argmax(vals>0.02)];jump=np.max(np.diff(vals))
    print('q',q,'first p with P>0.02',round(pc,3),'largest jump between neighbouring p',round(jump,3),'P at p=0.9',round(vals[-1],3),flush=True)
print('theory q=1: pc',2.4554/k,'q=0 pc',1/k)
