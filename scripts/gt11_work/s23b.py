import heapq, math, time, numpy as np, networkx as nx, scipy.sparse as sp
from scipy.sparse.csgraph import dijkstra, floyd_warshall, johnson, bellman_ford
exec(open('s23a.py').read().split('# A* on grid')[0])
# verify A* example
G={'S':[('A',4),('B',5),('C',1)],'A':[('G',5)],'B':[('A',3)],'C':[('A',2)],'G':[]}
h={'S':0,'A':1,'B':6,'C':5,'G':0}
exec(open('s23a.py').read().split('# inconsistent admissible example search; A* without reopening')[1].split('# hand example')[0])
print('noreopen',astar_noreopen(G,'S','G',h),'reopen',astar_reopen(G,'S','G',h))
# negative cycle: arbitrage
rate={('USD','EUR'):0.90,('EUR','GBP'):0.90,('GBP','USD'):1.25,('EUR','USD'):1/0.9*0.99,('GBP','EUR'):1/0.9*0.99,('USD','GBP'):0.8*0.99}
D=nx.DiGraph();[D.add_edge(a,b,weight=-math.log(r)) for (a,b),r in rate.items()]
print('neg cycle',nx.negative_edge_cycle(D), [ (a,b,round(d['weight'],4)) for a,b,d in D.edges(data=True) if (a,b) in [('USD','EUR'),('EUR','GBP'),('GBP','USD')]])
print('cycle gain',0.9*0.9*1.25, -math.log(0.9*0.9*1.25))
# Floyd-Warshall diag
nodes=list(D.nodes);ix={u:i for i,u in enumerate(nodes)};M=np.full((3,3),np.inf);np.fill_diagonal(M,0)
for a,b,d in D.edges(data=True):M[ix[a],ix[b]]=d['weight']
for k in range(3):M=np.minimum(M,M[:,[k]]+M[[k],:])
print('FW diag',np.diag(M))
# Johnson reweighting example
E=[('s','a',3),('s','b',2),('a','c',-2),('b','c',4),('c','d',1),('b','d',7)]
H=nx.DiGraph();H.add_weighted_edges_from(E);
Hq=H.copy();Hq.add_weighted_edges_from([('q',u,0) for u in H.nodes])
hh=nx.single_source_bellman_ford_path_length(Hq,'q');print('h',hh)
print([(u,v,w+hh[u]-hh[v]) for u,v,w in E])
print(nx.johnson(H,weight='weight')['s']['d'] if False else dict(nx.single_source_bellman_ford_path_length(H,'s')))
# DFS classification
Dg={'a':['b','c'],'b':['d'],'c':['d','a'],'d':[ ],'e':['d','f'],'f':['e']}
t=[0];disc={};fin={};typ={}
def dfs(u):
    t[0]+=1;disc[u]=t[0]
    for v in Dg[u]:
        if v not in disc: typ[(u,v)]='tree';dfs(v)
        elif v not in fin: typ[(u,v)]='back'
        elif disc[u]<disc[v]: typ[(u,v)]='forward'
        else: typ[(u,v)]='cross'
    t[0]+=1;fin[u]=t[0]
for u in Dg:
    if u not in disc:dfs(u)
print(disc,fin,typ)
# bidirectional dijkstra settle counts on RGG + grid
def settled_dijkstra(G,s,t):
    dist={s:0};pq=[(0,s)];done=set()
    while pq:
        d,u=heapq.heappop(pq)
        if u in done:continue
        done.add(u)
        if u==t:return d,len(done)
        for v,a in G[u].items():
            nd=d+a['weight']
            if nd<dist.get(v,1e18):dist[v]=nd;heapq.heappush(pq,(nd,v))
def bidir(G,s,t):
    dist=[{s:0},{t:0}];pq=[[(0,s)],[(0,t)]];done=[set(),set()];best=1e18
    while pq[0] and pq[1]:
        side=0 if pq[0][0][0]<=pq[1][0][0] else 1
        d,u=heapq.heappop(pq[side])
        if u in done[side]:continue
        done[side].add(u)
        if u in dist[1-side]:best=min(best,d+dist[1-side][u])
        for v,a in G[u].items():
            nd=d+a['weight']
            if nd<dist[side].get(v,1e18):
                dist[side][v]=nd;heapq.heappush(pq[side],(nd,v))
                if v in dist[1-side]:best=min(best,nd+dist[1-side][v])
        if pq[0] and pq[1] and pq[0][0][0]+pq[1][0][0]>=best:break
    return best,len(done[0])+len(done[1])
rng=np.random.default_rng(3)
R=nx.random_geometric_graph(20000,0.014,seed=2);pos=nx.get_node_attributes(R,'pos')
for u,v in R.edges:R[u][v]['weight']=math.dist(pos[u],pos[v])
cc=max(nx.connected_components(R),key=len);R=R.subgraph(cc).copy()
nl=list(R.nodes);res=[]
for _ in range(20):
    s,t=rng.choice(nl,2,replace=False);a=settled_dijkstra(R,s,t);b=bidir(R,s,t);assert abs(a[0]-b[0])<1e-9;res.append((a[1],b[1]))
print('RGG n',R.number_of_nodes(),'m',R.number_of_edges(),'mean settled dijk,bidir',np.mean(res,axis=0))
# APSP timings
for n,c in ((400,4),(400,100)):
    g=nx.gnm_random_graph(n,n*c//2,seed=1);
    for u,v in g.edges:g[u][v]['weight']=float(rng.integers(1,10))
    A=nx.to_scipy_sparse_array(g,weight='weight',format='csr');out=[]
    for f in (lambda:dijkstra(A),lambda:floyd_warshall(A),lambda:johnson(A)):
        t0=time.perf_counter();f();out.append(round(time.perf_counter()-t0,4))
    print('APSP n',n,'m',g.number_of_edges(),'dijk,fw,johnson s',out)
# distance vector count to infinity
INF=16
def dv(split):
    # chain A-B-C ; link B-C fails at t=0 ; distances to C
    dA,dB=2,1; out=[(dA,dB)]
    for it in range(20):
        # B: no direct link now; learns from A (and A from B)
        advA=dA; advB=dB
        if split: advB_to_A=INF  # B poisons route to C toward A since it goes via A? B's route via A
        nB=min(INF,advA+1) if not (split and False) else INF
        nA=min(INF,advB+1) if not split else INF  # with poisoned reverse A's route to C goes via B so B advertises inf to A
        # B's route to C goes (after failure) through A only if A advertises; A's route via B => A poisons to B
        nB=min(INF,advA+1) if not split else INF
        dA,dB=nA,nB; out.append((dA,dB))
        if dA>=INF and dB>=INF:break
    return out
print('plain',dv(False));print('split',dv(True))
