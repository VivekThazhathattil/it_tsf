import numpy as np, networkx as nx, itertools, math, random
def maxmatch(D):
    B=nx.Graph();B.add_nodes_from([('o',u) for u in D],bipartite=0);B.add_nodes_from([('i',u) for u in D],bipartite=1)
    B.add_edges_from((('o',u),('i',v)) for u,v in D.edges)
    M=nx.bipartite.hopcroft_karp_matching(B,top_nodes=[('o',u) for u in D]);return M
def ND(D):return max(len(D)-len(maxmatch(D))//2,1)
# classification on small example, brute-force enumerate max matchings
D=nx.DiGraph([(0,1),(0,2),(1,3),(2,3),(3,4),(4,1),(2,5),(5,2),(0,5)])
E=list(D.edges);n=len(D);msz=len(maxmatch(D))//2
mm=[]
for sub in itertools.combinations(E,msz):
    if len({u for u,v in sub})==msz and len({v for u,v in sub})==msz:mm.append(set(sub))
print('N',n,'max matching',msz,'N_D',ND(D),'#max matchings',len(mm))
for e in E:
    k=sum(e in M for M in mm);print(e,'in',k,'of',len(mm),'->','critical' if k==len(mm) else 'redundant' if k==0 else 'ordinary')
for v in D:
    un=sum(all(vv!=v for _,vv in M) for M in mm);print('node',v,'unmatched(driver) in',un,'of',len(mm),'->','critical' if un==len(mm) else 'redundant' if un==0 else 'intermittent')
# multilayer
def er_dir(n,c,rg):
    return [(i,j) for i,j in zip(*np.nonzero(rg.random((n,n))<c/n)) if i!=j]
rg=np.random.default_rng(2);N=400;c=1.5
for trial in range(1):
    e1=er_dir(N,c,rg);e2=er_dir(N,c,rg)
    L1=nx.DiGraph();L1.add_nodes_from(range(N));L1.add_edges_from(e1);L2=nx.DiGraph();L2.add_nodes_from(range(N));L2.add_edges_from(e2)
    base=ND(L1)+ND(L2);print('ND layer1',ND(L1),'layer2',ND(L2),'sum',base)
    for p in (0.0,0.01,0.05,0.1,0.3,1.0):
        S=nx.DiGraph();S.add_nodes_from([(a,i) for a in (1,2) for i in range(N)])
        S.add_edges_from(((1,i),(1,j)) for i,j in e1);S.add_edges_from(((2,i),(2,j)) for i,j in e2)
        for i in range(N):
            if rg.random()<p:S.add_edge((1,i),(2,i))
            if rg.random()<p:S.add_edge((2,i),(1,i))
        print('inter-layer link prob p',p,'N_D supra',ND(S),'of',2*N)
    # aggregated
    Ag=nx.DiGraph();Ag.add_nodes_from(range(N));Ag.add_edges_from(e1);Ag.add_edges_from(e2);print('aggregated N_D',ND(Ag))
