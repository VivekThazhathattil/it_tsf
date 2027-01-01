import numpy as np, math, networkx as nx
docs={'d1':'vortex ring vortex dynamics','d2':'turbulence cascade energy','d3':'vortex shedding behind a cylinder','d4':'network centrality and pagerank','d5':'pagerank on a web graph and vortex network'}
tok={k:v.split() for k,v in docs.items()};V=sorted({w for t in tok.values() for w in t});N=len(docs)
df={w:sum(w in t for t in tok.values()) for w in V};idf={w:math.log(N/df[w]) for w in V}
def vec(t):return np.array([t.count(w)*idf[w] for w in V])
q='vortex network'.split();qv=vec(q)
for k,t in tok.items():
    v=vec(t);print(k,round(float(v@qv/(np.linalg.norm(v)*np.linalg.norm(qv)+1e-12)),4))
print({w:(df[w],round(idf[w],3)) for w in ('vortex','network','pagerank','a')})
# power iteration iterations
G=nx.gnp_random_graph(2000,0.003,seed=1,directed=True)
n=2000;A=nx.to_numpy_array(G);out=A.sum(1);P=np.where(out[:,None]>0,A/np.maximum(out[:,None],1),1/n)
for al in (0.5,0.85,0.99):
    x=np.ones(n)/n;
    ref=np.linalg.solve(np.eye(n)-al*P.T,(1-al)/n*np.ones(n))
    for it in range(1,5000):
        x=al*P.T@x+(1-al)/n
        if np.abs(x-ref).sum()<1e-8:break
    print('alpha',al,'iters',it,'predicted',math.log(1e-8)/math.log(al))
