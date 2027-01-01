import numpy as np, networkx as nx, math, collections
G=nx.karate_club_graph()
Q=[];nc=[]
for s in range(300):
    c=nx.community.louvain_communities(G,seed=s);Q.append(nx.community.modularity(G,c));nc.append(len(c))
print('louvain Q min,max,mean',min(Q),max(Q),np.mean(Q),collections.Counter(np.round(Q,4)).most_common(5),collections.Counter(nc))
# same seed repeat
a=[sorted(map(sorted,nx.community.louvain_communities(G,seed=1))) for _ in range(3)];print('same seed identical',a[0]==a[1]==a[2])
# spring layout seed sensitivity: displacement of node 0 after procrustes? just show positions differ
p1=nx.spring_layout(G,seed=1);p2=nx.spring_layout(G,seed=2);print('pos0',p1[0],p2[0])
# validation known results
n,k=1000,10;W=nx.watts_strogatz_graph(n,k,0);print('ring C',nx.average_clustering(W),3*(k-2)/(4*(k-1)),'L',nx.average_shortest_path_length(W),'approx n/(2k)',n/(2*k))
c=2.0;er=[nx.gnp_random_graph(4000,c/4000,seed=s) for s in range(5)];from scipy.optimize import brentq
S=brentq(lambda x:x-(1-math.exp(-c*x)),0.1,1);print('ER giant',np.mean([len(max(nx.connected_components(g),key=len))/4000 for g in er]),S)
# degree-preserving rewiring null: clustering of karate vs null
C0=nx.transitivity(G);nul=[]
for s in range(200):
    H=G.copy();nx.double_edge_swap(H,nswap=10*G.number_of_edges(),max_tries=10**5,seed=s);nul.append(nx.transitivity(H))
print('karate transitivity',C0,'null mean',np.mean(nul),'sd',np.std(nul),'z',(C0-np.mean(nul))/np.std(nul))
# memory arithmetic
for n,m in ((10**5,10**6),(10**6,10**7),(10**9,10**10)):
    dense_bits=n*n/8;csr=(n+1)*8+2*m*4 if n<2**32 else None;el=m*16
    print(n,m,'dense bit matrix GB',dense_bits/1e9,'dense float64 GB',n*n*8/1e9,'CSR int32 ids undirected (2m entries) GB',((n+1)*8+2*m*4)/1e9,'edge list 2x int64 GB',m*16/1e9)
