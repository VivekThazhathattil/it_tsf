import heapq, random, itertools, math, numpy as np, networkx as nx
# A* on grid
def grid(n=30,seed=1,p=0.25):
    r=random.Random(seed); blocked={(i,j) for i in range(n) for j in range(n) if r.random()<p}
    blocked-= {(0,0),(n-1,n-1)}; return n,blocked
def nb(n,bl,u):
    for d in ((1,0),(-1,0),(0,1),(0,-1)):
        v=(u[0]+d[0],u[1]+d[1])
        if 0<=v[0]<n and 0<=v[1]<n and v not in bl: yield v
def astar(n,bl,s,t,h):
    g={s:0};pq=[(h(s),s)];closed=set();ex=0
    while pq:
        f,u=heapq.heappop(pq)
        if u in closed: continue
        closed.add(u);ex+=1
        if u==t: return g[u],ex
        for v in nb(n,bl,u):
            if g[u]+1<g.get(v,1e9): g[v]=g[u]+1;heapq.heappush(pq,(g[v]+h(v),v))
    return None,ex
for seed in range(1,40):
    n,bl=grid(30,seed,0.2);s=(0,0);t=(29,29)
    man=lambda u:abs(u[0]-29)+abs(u[1]-29)
    d0,e0=astar(n,bl,s,t,lambda u:0)
    if d0 is None: continue
    d1,e1=astar(n,bl,s,t,man); d2,e2=astar(n,bl,s,t,lambda u:2*man(u)); d3,e3=astar(n,bl,s,t,lambda u:1.0*man(u)*0.5)
    print(seed,'free',n*n-len(bl),'dijk',d0,e0,'manh',d1,e1,'2manh',d2,e2,'half',d3,e3)
    if seed>8:break
# inconsistent admissible example search; A* without reopening
def astar_noreopen(G,s,t,h):
    g={s:0};pq=[(h[s],s)];closed=set()
    while pq:
        f,u=heapq.heappop(pq)
        if u in closed: continue
        closed.add(u)
        if u==t: return g[u]
        for v,w in G[u]:
            if g[u]+w<g.get(v,1e9) and v not in closed: g[v]=g[u]+w;heapq.heappush(pq,(g[v]+h[v],v))
def astar_reopen(G,s,t,h):
    g={s:0};pq=[(h[s],s)]
    while pq:
        f,u=heapq.heappop(pq)
        if f>g[u]+h[u]: continue
        if u==t: return g[u]
        for v,w in G[u]:
            if g[u]+w<g.get(v,1e9): g[v]=g[u]+w;heapq.heappush(pq,(g[v]+h[v],v))
# hand example: S->A 1, S->B 2? find
G={'S':[('A',1),('B',2)],'A':[('G',100)],'B':[('A',1)],'G':[]}
# exact dist to G: A:100,B:101,S:101 ; try h: use search
rng=random.Random(5);found=None
nodes=['S','A','B','C','G']
for _ in range(200000):
    G={u:[] for u in nodes}
    for u in nodes[:-1]:
        for v in nodes[1:]:
            if u!=v and rng.random()<0.45: G[u].append((v,rng.randint(1,5)))
    H=nx.DiGraph();[H.add_edge(u,v,weight=w) for u in G for v,w in G[u]]
    if 'S' not in H or 'G' not in H or not nx.has_path(H,'S','G'):continue
    d=nx.shortest_path_length(H.reverse(),'G',weight='weight')
    h={u:(d.get(u,0) if u in d else 0) for u in nodes}
    for u in nodes[:-1]:
        if u!='G' and u in d: h[u]=rng.randint(0,d[u])
    h['G']=0
    a=astar_noreopen(G,'S','G',h);b=astar_reopen(G,'S','G',h)
    if a is not None and b is not None and a>b:
        cons=all(h[u]<=w+h[v] for u in G for v,w in G[u]);
        if sum(len(G[u]) for u in G)<=6: found=(G,h,a,b,cons);break
print(found)
