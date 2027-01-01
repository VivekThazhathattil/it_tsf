import numpy as np, networkx as nx, itertools
G=nx.karate_club_graph()
cl=[c for c in nx.enumerate_all_cliques(G)];f={}
for c in cl:f[len(c)]=f.get(len(c),0)+1
print('f-vector (nodes,edges,triangles,...)',[f[k] for k in sorted(f)],'chi',sum((-1)**(k-1)*f[k] for k in f))
simp={k:sorted(tuple(sorted(c)) for c in cl if len(c)==k) for k in f}
def bd(k):  # boundary from k-simplices (size k) to (k-1)-simplices
    idx={s:i for i,s in enumerate(simp[k-1])};M=np.zeros((len(simp[k-1]),len(simp[k])))
    for j,s in enumerate(simp[k]):
        for t in range(k):M[idx[s[:t]+s[t+1:]],j]=(-1)**t
    return M
rk={k:np.linalg.matrix_rank(bd(k)) for k in range(2,max(f)+1)}
dims={k:len(simp[k]) for k in simp};b={}
b[0]=dims[1]-rk[2]*0-np.linalg.matrix_rank(bd(2)) if False else None
r={k:np.linalg.matrix_rank(bd(k)) for k in range(2,max(f)+1)};r[max(f)+1]=0
beta=[dims[1]-r[2]]  # beta0 = n - rank d1 ; d1 is edges->nodes = bd(2)
beta=[dims[1]-r[2]]
for k in range(2,max(f)+1):
    beta.append(dims[k]-r[k+1]-r[k] if k>2 else dims[2]-r[3]-r[2])
print('rank boundaries',r,'betti',beta)
print('graph cycle rank m-n+1',G.number_of_edges()-G.number_of_nodes()+1)
# Les Mis weighted filtration
exec(open('ph.py').read().split('def betti_direct')[0])
L=nx.les_miserables_graph();nodes=list(L);ix={u:i for i,u in enumerate(nodes)};wmax=max(d['weight'] for _,_,d in L.edges(data=True))
val=lambda u,v:wmax+1-L[u][v]['weight']
simp=[(0.0,0,(ix[u],)) for u in nodes]
for u,v in L.edges:simp.append((val(u,v),1,tuple(sorted((ix[u],ix[v])))))
tri=[c for c in nx.enumerate_all_cliques(L) if len(c)==3]
for c in tri:simp.append((max(val(a,b) for a,b in itertools.combinations(c,2)),2,tuple(sorted(ix[x] for x in c))))
simp.sort(key=lambda s:(s[0],s[1],s[2]));index={s[2]:k for k,s in enumerate(simp)}
cols=[set() if d==0 else {index[tuple(x for x in s if x!=v)] for v in s} for f_,d,s in simp];low={};paired=set();bars={0:[],1:[]}
for k in range(len(simp)):
    c=cols[k]
    while c and max(c) in low:c=c^cols[low[max(c)]]
    cols[k]=c
    if c:low[max(c)]=k
for l,k in low.items():
    paired|={l,k};d=simp[l][1]
    if d in bars and simp[k][0]>simp[l][0]+1e-12:bars[d].append((simp[l][0],simp[k][0]))
inf0=sum(1 for k,s in enumerate(simp) if k not in paired and s[1]==0);inf1=sum(1 for k,s in enumerate(simp) if k not in paired and s[1]==1)
# convert filtration value back to weights
w=lambda v:wmax+1-v
print('Les Mis: nodes',len(nodes),'edges',L.number_of_edges(),'triangles',len(tri),'H0 finite bars',len(bars[0]),'infinite',inf0,'H1 finite',len(bars[1]),'H1 infinite',inf1)
mst=sorted((d['weight'] for _,_,d in nx.maximum_spanning_tree(L).edges(data=True)),reverse=True)
print('H0 death weights == maximum-spanning-tree weights?',sorted(w(d) for b,d in bars[0])==sorted(mst)[:len(bars[0])] or sorted((round(w(d)) for b,d in bars[0]))==sorted(round(x) for x in mst))
print('mst n edges',len(mst),'top MST weights',mst[:5],'smallest',mst[-5:])
top=sorted(bars[1],key=lambda x:-(x[1]-x[0]))[:5];print('longest H1 bars (weight at birth -> weight at death)',[(round(w(b)),round(w(d))) for b,d in top])
print('cycle rank graph',L.number_of_edges()-len(nodes)+nx.number_connected_components(L),'H1 bars total (finite+inf)',len(bars[1])+inf1)
