import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, numpy as np, networkx as nx
from scipy.optimize import brentq
import matplotlib.pyplot as plt
rng=np.random.default_rng(5); k=4.0
def g(y):
    if k*y<=1: return 0.0
    f=brentq(lambda f:f-np.exp(-k*y*(1-f)),0,1-1e-12); return 1-f
def theory(p):
    x=1.0
    for _ in range(5000): x=p*g(x)
    return x*g(x) if x>1e-4 else 0.0
def sim(N,p,seed):
    A=nx.fast_gnp_random_graph(N,k/N,seed=seed); B=nx.fast_gnp_random_graph(N,k/N,seed=seed+1000)
    aA=rng.random(N)<p; aB=np.ones(N,bool)
    while True:
        old=(aA.sum(),aB.sum())
        for G,a,b in ((A,aA,aB),(B,aB,aA)):
            sub=G.subgraph(np.flatnonzero(a)); comp=max(nx.connected_components(sub),key=len) if sub.number_of_nodes() else set()
            m=np.zeros(N,bool); m[list(comp)]=True; a[:]=m; b[:]=b&m
        if (aA.sum(),aB.sum())==old: break
    return aA.sum()/N
ps=np.linspace(0.05,1,191); fig,ax=plt.subplots(figsize=(5.2,3.4))
ax.plot(ps,[p*g(p) for p in ps],'k-',label='single network (theory)')
ax.plot(ps,[theory(p) for p in ps],'r--',label='two interdependent networks (theory)')
pp=np.array([0.3,0.5,0.6,0.62,0.64,0.7,0.8,0.9]); ax.plot(pp,[sim(20000,p,1) for p in pp],'bo',ms=3.5,label='interdependent, simulation')
ax.plot(pp[:3],[ (lambda N,p: max(len(c) for c in nx.connected_components(nx.fast_gnp_random_graph(N,k/N,seed=3).subgraph(np.flatnonzero(rng.random(N)<p))))/N)(20000,p) for p in pp[:3]],'cs',ms=3.5,label='single, simulation')
ax.axvline(2.4554/k,color='r',ls=':',lw=0.9); ax.axvline(1/k,color='k',ls=':',lw=0.9)
ax.set_xlabel('fraction $p$ of nodes surviving the initial attack'); ax.set_ylabel('surviving (mutual) giant fraction'); ax.legend(loc='upper left',fontsize=8); fig.tight_layout()
fs.save(fig,'ch36_gt_interdep',source_data=['theory + simulation ER N=20000 mean degree 4'],params=dict(k=k,N=20000))
