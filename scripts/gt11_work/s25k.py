import numpy as np, networkx as nx, itertools, warnings
warnings.filterwarnings('ignore')
G=nx.karate_club_graph();n=34
def katz(Gx,b=0.05):
    A=nx.to_numpy_array(Gx,nodelist=range(n));return np.linalg.inv(np.eye(n)-b*A)-np.eye(n)
def auc(sc,test,neg):
    pos=[sc(*e) for e in test];ng=[sc(*e) for e in neg];return np.mean([(p>q)+0.5*(p==q) for p in pos for q in ng])
nonE=[e for e in itertools.combinations(range(n),2) if not G.has_edge(*e)]
res={k:[] for k in ('katz clean','katz leak','pa clean','pa leak','cn clean','cn leak')}
for s in range(60):
    rng=np.random.default_rng(s);E=list(G.edges);rng.shuffle(E);test=E[:15];neg=[nonE[i] for i in rng.choice(len(nonE),15,replace=False)]
    Gtr=G.copy();Gtr.remove_edges_from(test);Kc=katz(Gtr);Kl=katz(G)
    res['katz clean'].append(auc(lambda u,v:Kc[u,v],test,neg));res['katz leak'].append(auc(lambda u,v:Kl[u,v],test,neg))
    res['pa clean'].append(auc(lambda u,v:Gtr.degree(u)*Gtr.degree(v),test,neg));res['pa leak'].append(auc(lambda u,v:G.degree(u)*G.degree(v),test,neg))
    cn=lambda Gx:(lambda u,v:len(list(nx.common_neighbors(Gx,u,v))));res['cn clean'].append(auc(cn(Gtr),test,neg));res['cn leak'].append(auc(cn(G),test,neg))
print({k:round(float(np.mean(v)),3) for k,v in res.items()})
