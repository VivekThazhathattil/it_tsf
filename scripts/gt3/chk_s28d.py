import numpy as np, networkx as nx, itertools
from scipy.optimize import brentq
from scipy import ndimage
S=lambda c: brentq(lambda s:s-1+np.exp(-c*s),1e-9,1)
for e in [0.2,0.1,0.05,0.01]: print('eps',e,'S',S(1+e),'2eps',2*e,'ratio',S(1+e)/(2*e))
# 2D site percolation spanning probability
rng=np.random.default_rng(0)
def span(L,p):
    a=rng.random((L,L))<p;lab,nl=ndimage.label(a);top=set(lab[0][lab[0]>0]);bot=set(lab[-1][lab[-1]>0]);return len(top&bot)>0, (np.bincount(lab.ravel())[1:].max()/L**2 if nl else 0)
for L in [32,64,128,256]:
    res=[]
    for p in [0.55,0.5927,0.63]:
        r=[span(L,p) for _ in range(200)];res.append((p,np.mean([x[0] for x in r]),np.mean([x[1] for x in r])))
    print(L,[(a,round(b,3),round(c,3)) for a,b,c in res])
# estimate pc: crossing prob =0.5 interpolation at L=256
L=256;ps=np.linspace(0.57,0.62,11);cp=[np.mean([span(L,p)[0] for _ in range(150)]) for p in ps];print('pc est',np.interp(0.5,cp,ps),cp)
# bond percolation square lattice pc=1/2 quick
# site/bond on ER: critical largest cluster
# Controllability
def ndrivers(edges,n):
    B=nx.Graph();B.add_nodes_from([('o',i) for i in range(n)],bipartite=0);B.add_nodes_from([('i',i) for i in range(n)],bipartite=1)
    B.add_edges_from((('o',i),('i',j)) for i,j in edges)
    M=nx.bipartite.maximum_matching(B,top_nodes=[('o',i) for i in range(n)]);msz=len(M)//2;return max(n-msz,1),msz
def kalman_rank(edges,n,drivers=None,seed=0):
    r=np.random.default_rng(seed);A=np.zeros((n,n))
    for i,j in edges: A[j,i]=r.normal()   # x_j driven by x_i
    return A
def nd_numeric(edges,n,seed=0):
    A=kalman_rank(edges,n,seed=seed);
    # minimal drivers by greedy: try nd drivers subsets
    nd,_=ndrivers(edges,n)
    best=None
    for comb in itertools.combinations(range(n),nd):
        Bm=np.zeros((n,nd));
        for c,i in enumerate(comb): Bm[i,c]=1
        K=np.hstack([np.linalg.matrix_power(A,k)@Bm for k in range(n)])
        if np.linalg.matrix_rank(K)==n: return nd,comb
    return nd,None
cases={'directed path 0->1->2->3->4':[(i,i+1) for i in range(4)],'directed cycle 5':[(i,(i+1)%5) for i in range(5)],'out-star centre 0 -> 1..4':[(0,i) for i in range(1,5)],'in-star 1..4 -> 0':[(i,0) for i in range(1,5)],'bidirectional path 0-1-2-3':[(0,1),(1,0),(1,2),(2,1),(2,3),(3,2)],'dilation? 0->1,0->2 ,1->3, 2->3':[(0,1),(0,2),(1,3),(2,3)]}
for k,e in cases.items():
    n=max(max(a,b) for a,b in e)+1;print(k,'N',n,'ND',ndrivers(e,n),'numeric (generic weights)',nd_numeric(e,n))
# exact controllability undirected: ND = max multiplicity of eigenvalue
for name,g in [('K5',nx.complete_graph(5)),('star6',nx.star_graph(5)),('path5',nx.path_graph(5)),('C6',nx.cycle_graph(6))]:
    A=nx.to_numpy_array(g);w=np.round(np.linalg.eigvalsh(A),6);from collections import Counter;print(name,'max eig multiplicity (exact controllability driver count)',max(Counter(w).values()))
# ER directed: fraction of drivers vs mean degree
for c in [1,2,4,8]:
    n=2000;g=nx.fast_gnp_random_graph(n,c/n,directed=True,seed=1);nd,msz=ndrivers(list(g.edges()),n);print('directed ER <k>_in=',c,'n_D=',nd/n)
# approx theory: n_D ~ e^{-c/2}? Poisson mean-field gives n_D = (W(c e^{-c})+W(...)+...)/(2c); print
from scipy.special import lambertw
for c in [1,2,4,8]:
    w1=lambertw(c*np.exp(-c)).real;w2=lambertw(c*np.exp(-c)*np.exp(0)).real
    print('c',c)
