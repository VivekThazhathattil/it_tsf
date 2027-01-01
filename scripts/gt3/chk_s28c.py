import numpy as np, networkx as nx
from scipy.optimize import brentq
def kappa(pk):
    k=np.arange(len(pk));return (k*k*pk).sum()/(k*pk).sum()
import numpy as np, networkx as nx, itertools, math
from scipy.optimize import brentq
np.set_printoptions(precision=4,suppress=True,linewidth=150)
from math import factorial
# generating function: Poisson c=2 and other
from math import factorial
pk=np.array([0.3,0.3,0.0,0.4]);k=np.arange(4);mean=(k*pk).sum()
G0=lambda x:(pk*x**k).sum();G1=lambda x:(k*pk*x**np.maximum(k-1,0)).sum()/mean
u=brentq(lambda x:G1(x)-x,0,0.999999) if kappa(pk)>2 else 1;print('mix u',u,'S',1-G0(u),'G1 prime(1)',((k*(k-1)*pk).sum()/mean))
# fixed point iteration roots: G1(u)=u; also u=1 root
f=lambda x:G1(x)-x;xs=np.linspace(0,1,11);print([round(f(x),3) for x in xs])
# simulate config model
N=200000;rng=np.random.default_rng(1);degs=rng.choice(4,size=N,p=pk)
if degs.sum()%2: degs[0]+=1
g=nx.configuration_model(degs.tolist(),seed=1);g=nx.Graph(g);g.remove_edges_from(nx.selfloop_edges(g))
print('config sim giant',len(max(nx.connected_components(g),key=len))/N)
# poisson c=2 with generating function mean comp size <s> = 1+ c/(1-c) for c<1
c=0.5;print('mean component size c=0.5: 1/(1-c)=',1/(1-c))
Ns=20000;gg=nx.fast_gnp_random_graph(Ns,c/Ns,seed=3);cs=[len(x) for x in nx.connected_components(gg)];print('sim mean comp size (size-biased: sum s^2/ sum s)',sum(s*s for s in cs)/sum(cs))
# component size distribution c=0.5: P(s)= e^{-cs}(cs)^{s-1}/s!
print('P(s=1) theory',np.exp(-c),'sim frac of nodes in size1',cs.count(1)/Ns,'frac of components size1 vs nodes')
