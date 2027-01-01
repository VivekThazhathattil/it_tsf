import numpy as np, networkx as nx, math, random, collections
rng=np.random.default_rng(7)
# 1 distributed search
def flood(G,s,ttl):
    seen={s};fr=[s];msgs=0
    for _ in range(ttl):
        nf=[]
        for u in fr:
            for v in G[u]:
                msgs+=1
                if v not in seen:seen.add(v);nf.append(v)
        fr=nf
    return len(seen),msgs
n=10000
er=nx.gnm_random_graph(n,3*n,seed=1);ba=nx.barabasi_albert_graph(n,3,seed=1)
for name,G in (('ER',er),('BA',ba)):
    for ttl in (2,3,4):
        r=[flood(G,int(s),ttl) for s in rng.integers(0,n,200)]
        a=np.mean(r,axis=0);print(name,'ttl',ttl,'reached frac',a[0]/n,'msgs',a[1],'msgs per new node',a[1]/a[0])
def rw_hit(G,s,t,maxs=10**6):
    u=s;c=0;nbr=G
    while u!=t:
        u=random.choice(nbr[u]);c+=1
        if c>maxs:break
    return c
random.seed(3)
Gb=nx.barabasi_albert_graph(3000,3,seed=2);adj={u:list(Gb[u]) for u in Gb};m=Gb.number_of_edges()
deg=dict(Gb.degree());nodes=list(Gb)
for lo,hi in ((3,3),(4,6),(20,10**9)):
    ts=[t for t in nodes if lo<=deg[t]<=hi][:60]
    hs=[np.mean([rw_hit(adj,random.choice(nodes),t) for _ in range(6)]) for t in ts]
    print('RW hit target deg',lo,hi,'sim',np.mean(hs),'2m/d avg',np.mean([2*m/deg[t] for t in ts]),'ntargets',len(ts))
def degree_seek(G,s,t,maxs=3000):
    u=s;seen={s};c=0
    while u!=t and c<maxs:
        if t in G[u]:u=t;c+=1;break
        cand=[v for v in G[u] if v not in seen] or list(G[u])
        u=max(cand,key=lambda v:G.degree(v));seen.add(u);c+=1
    return c
ps=[(random.choice(nodes),random.choice(nodes)) for _ in range(300)]
print('degree seek mean steps',np.mean([degree_seek(Gb,s,t) for s,t in ps if s!=t]),'RW mean',np.mean([rw_hit(adj,s,t) for s,t in ps[:100] if s!=t]),'shortest',np.mean([nx.shortest_path_length(Gb,s,t) for s,t in ps if s!=t]))
# 2 Kleinberg
def kleinberg(L,r,npairs,seed):
    rg=np.random.default_rng(seed)
    dx=np.arange(L);dxs=np.minimum(dx,L-dx)
    DX,DY=np.meshgrid(dx,dx,indexing='ij');dist=dxs[DX]+dxs[DY]
    flat=dist.ravel();w=np.zeros(flat.shape);nz=flat>0;w[nz]=flat[nz].astype(float)**(-r);w/=w.sum()
    n=L*L;off=rg.choice(n,size=n,p=w);ox=off//L;oy=off%L
    X=np.arange(n)//L;Y=np.arange(n)%L
    cx=(X+ox)%L;cy=(Y+oy)%L
    def d(ax,ay,bx,by):
        a=abs(ax-bx);b=abs(ay-by);return min(a,L-a)+min(b,L-b)
    steps=[]
    for _ in range(npairs):
        s=rg.integers(n);t=rg.integers(n)
        if s==t:continue
        tx,ty=t//L,t%L;ux,uy=s//L,s%L;c=0
        while (ux,uy)!=(tx,ty):
            cands=[((ux+1)%L,uy),((ux-1)%L,uy),(ux,(uy+1)%L),(ux,(uy-1)%L),(int(cx[ux*L+uy]),int(cy[ux*L+uy]))]
            ux,uy=min(cands,key=lambda p:d(p[0],p[1],tx,ty));c+=1
        steps.append(c)
    return np.mean(steps)
import json
res={}
for L in (50,100,200,400):
    res[L]={r:kleinberg(L,r,300 if L<400 else 200,L) for r in (0,1,1.5,2,2.5,3,4)}
    print(L,{r:round(v,1) for r,v in res[L].items()},flush=True)
json.dump(res,open('kleinberg.json','w'))
# 3 greedy routing RGG
def rgg_greedy(n,deg,seed,npairs=1500):
    rg=np.random.default_rng(seed);P=rg.random((n,2));r=math.sqrt(deg/(math.pi*n))
    from scipy.spatial import cKDTree
    T=cKDTree(P);nb=T.query_ball_point(P,r)
    G=nx.Graph();G.add_nodes_from(range(n));[G.add_edge(i,j) for i in range(n) for j in nb[i] if j>i]
    big=max(nx.connected_components(G),key=len);bl=list(big);succ=0;st=[]
    for _ in range(npairs):
        s,t=rg.choice(bl,2,replace=False);u=s;c=0
        while u!=t:
            cand=[v for v in nb[u] if v!=u]
            if t in cand:u=t;c+=1;break
            best=min(cand,key=lambda v:np.sum((P[v]-P[t])**2)) if cand else u
            if np.sum((P[best]-P[t])**2)>=np.sum((P[u]-P[t])**2):break
            u=best;c+=1
        if u==t:succ+=1;st.append(c/nx.shortest_path_length(G,s,t))
    return succ/npairs,np.mean(st),len(big)/n
for deg in (4,6,8,12,16,24):print('RGG greedy mean deg',deg,rgg_greedy(2000,deg,1))
# 4 reachability directed ER
from scipy.optimize import brentq
for c in (0.5,1,1.5,2,3,4):
    n=4000;D=nx.gnp_random_graph(n,c/n,seed=1,directed=True)
    scc=max(nx.strongly_connected_components(D),key=len);s0=next(iter(scc))
    out=nx.descendants(D,s0)|{s0};inn=nx.ancestors(D,s0)|{s0}
    # fraction of ordered pairs reachable from sample
    smp=rng.choice(n,150,replace=False);fr=np.mean([len(nx.descendants(D,int(u))) for u in smp])/n
    S=brentq(lambda x:x-(1-math.exp(-c*x)),1e-6,1) if c>1 else 0
    print('dir ER c',c,'SCC',len(scc)/n,'OUT',len(out)/n,'IN',len(inn)/n,'pairs reach',fr,'S',S,'S^2',S*S)
