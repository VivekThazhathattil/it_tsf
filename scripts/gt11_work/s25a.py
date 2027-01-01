import numpy as np, networkx as nx, itertools, math
from scipy.linalg import solve_continuous_lyapunov, expm
def kal(A,B):
    n=A.shape[0];M=[B];
    for _ in range(n-1):M.append(A@M[-1])
    return np.linalg.matrix_rank(np.hstack(M),tol=1e-9)
def Lap(G):return nx.laplacian_matrix(G).toarray().astype(float)
# star with hub driver
for n in (6,10):
    S=nx.star_graph(n-1);A=-Lap(S);B=np.zeros((n,1));B[0]=1
    print('star n',n,'Kalman rank driver hub',kal(A,B),'driver leaf',kal(A,np.eye(n)[:,[1]]))
P=nx.path_graph(5);A=-Lap(P);print('path5 driver end',kal(A,np.eye(5)[:,[0]]),'driver mid',kal(A,np.eye(5)[:,[2]]))
# energy scaling: path with driver at one end, target = far-end unit state, infinite horizon Gramian
def energy(n,kind):
    if kind=='path':A=-Lap(nx.path_graph(n))-np.eye(n)*0  # singular mode; add damping
    A=-(Lap(nx.path_graph(n))+np.eye(n))
    B=np.zeros((n,1));B[0]=1
    W=solve_continuous_lyapunov(A,-B@B.T);xf=np.zeros(n);xf[-1]=1
    return xf@np.linalg.solve(W,xf),np.linalg.cond(W)
for n in (3,5,8,10,12):
    e,c=energy(n,'path');print('path n',n,'energy to hit far end',e,'cond W',c)
# all nodes driven: energy trivial
# ring with 1 driver
for n in (6,7,8):
    A=-(Lap(nx.cycle_graph(n))+np.eye(n));print('cycle',n,'Kalman rank 1 driver',kal(A,np.eye(n)[:,[0]]))
# observability
for n,idx in ((5,0),(5,2),(5,1)):
    A=nx.to_numpy_array(nx.path_graph(n));C=np.zeros((1,n));C[0,idx]=1
    print('path',n,'sensor',idx,'obs rank',kal(A.T,C.T))
# structural controllability/observability directed
def ND(D):
    B=nx.Graph();B.add_nodes_from([('o',u) for u in D],bipartite=0);B.add_nodes_from([('i',u) for u in D],bipartite=1)
    B.add_edges_from((('o',u),('i',v)) for u,v in D.edges)
    M=nx.bipartite.hopcroft_karp_matching(B,top_nodes=[('o',u) for u in D]);msz=len(M)//2
    return max(len(D)-msz,1),msz
Dg=nx.DiGraph([(0,1),(0,2),(1,3),(2,3),(3,4),(4,1),(2,5)])
print('N_D',ND(Dg),'N_S (sensors = N_D of reversed)',ND(Dg.reverse()))
# pinning
def pin(G,S):
    L=Lap(G);P=np.zeros(len(G));P[list(S)]=1;return np.linalg.eigvalsh(L+np.diag(P))[0]
for name,G,S in (('path20 end',nx.path_graph(20),[0]),('path20 mid',nx.path_graph(20),[10]),('ring20',nx.cycle_graph(20),[0]),('star20 hub',nx.star_graph(19),[0]),('star20 leaf',nx.star_graph(19),[1]),('complete20',nx.complete_graph(20),[0])):
    L=Lap(G);ev=np.linalg.eigvalsh(L);print(name,'lambda_min(L+P)',round(pin(G,S),5),'lambda2',round(ev[1],4),'eigenratio',round(ev[-1]/ev[1],2))
Gb=nx.barabasi_albert_graph(100,2,seed=1);hub=max(Gb.degree,key=lambda x:x[1])[0];leaf=min(Gb.degree,key=lambda x:x[1])[0]
print('BA100 pin hub',pin(Gb,[hub]),'pin min-degree',pin(Gb,[leaf]),'hub deg',Gb.degree(hub))
# greedy best pinned: top-k vs by degree
def best1(G):return max(G,key=lambda u:pin(G,[u]))
print('BA best single pin',best1(Gb),Gb.degree(best1(Gb)),pin(Gb,[best1(Gb)]))
print('path20 convergence time scale 1/lambda_min: end',1/pin(nx.path_graph(20),[0]),'mid',1/pin(nx.path_graph(20),[10]))
# lambda2 optimisation
P=nx.path_graph(12);l2=lambda G:np.linalg.eigvalsh(Lap(G))[1]
cand=[e for e in itertools.combinations(range(12),2) if not P.has_edge(*e)]
def add(G,es):H=G.copy();H.add_edges_from(es);return H
b1=max(cand,key=lambda e:l2(add(P,[e])));print('base',l2(P),'best single edge',b1,l2(add(P,[b1])))
best3=max(itertools.combinations(cand,3),key=lambda es:l2(add(P,es)));print('best 3 edges',best3,l2(add(P,best3)))
G=P.copy();gr=[]
for _ in range(3):
    e=max([c for c in cand if not G.has_edge(*c)],key=lambda e:l2(add(G,[e])));G.add_edge(*e);gr.append(e)
print('greedy',gr,l2(G))
# non-submodularity search on P8
P8=nx.path_graph(8);c8=[e for e in itertools.combinations(range(8),2) if not P8.has_edge(*e)];found=[]
for e in c8:
    for f in c8:
        if e<f:
            g_e=l2(add(P8,[e]))-l2(P8);g_ef=l2(add(P8,[e,f]))-l2(add(P8,[f]))
            if g_ef>g_e+1e-9:found.append((e,f,g_e,g_ef))
print('submodularity violated for',len(found),'pairs of',len(c8)*(len(c8)-1)//2,found[:2])
# random greedy vs best also : ring of K? ; effective resistance interplay
