import numpy as np, networkx as nx, math, itertools, random
from scipy.optimize import minimize_scalar
def stress(G,pos,nodes=None):
    nodes=list(G);D=dict(nx.all_pairs_shortest_path_length(G));P=np.array([pos[u] for u in nodes])
    iu=np.triu_indices(len(nodes),1);E=np.linalg.norm(P[:,None]-P[None],axis=2)[iu]
    d=np.array([[D[u][v] for v in nodes] for u in nodes])[iu];w=d**-2.
    f=lambda s:np.sum(w*(s*E-d)**2);s=minimize_scalar(f).x;return f(s)/np.sum(w)
gs={'grid10x10':nx.grid_2d_graph(10,10),'tree b2 d5':nx.balanced_tree(2,5),'karate':nx.karate_club_graph(),'dodecahedron':nx.dodecahedral_graph(),'ER n=100 c=4 gcc':None,'cycle60':nx.cycle_graph(60)}
g=nx.gnp_random_graph(100,0.04,seed=3);gs['ER n=100 c=4 gcc']=g.subgraph(max(nx.connected_components(g),key=len)).copy()
for name,G in gs.items():
    G=nx.convert_node_labels_to_integers(G)
    out={}
    out['FR']=stress(G,nx.spring_layout(G,seed=1,iterations=200));out['KK']=stress(G,nx.kamada_kawai_layout(G))
    try: out['spectral']=stress(G,nx.spectral_layout(G))
    except Exception as e:out['spectral']=None
    out['circular']=stress(G,nx.circular_layout(G));out['random']=stress(G,nx.random_layout(G,seed=1))
    print(name,G.number_of_nodes(),{k:round(v,3) for k,v in out.items()})
# Tutte on dodecahedron
G=nx.dodecahedral_graph();emb_ok,emb=nx.check_planarity(G)
faces=set()
# find faces
seen=set();fl=[]
for u,v in emb.edges():
    if (u,v) in seen:continue
    f=emb.traverse_face(u,v,mark_half_edges=seen);fl.append(f)
print('faces',len(fl),sorted(len(f) for f in fl))
outer=[f for f in fl if len(f)==5][0]
pos={}
for i,u in enumerate(outer):pos[u]=np.array([math.cos(2*math.pi*i/5),math.sin(2*math.pi*i/5)])
inner=[u for u in G if u not in outer];idx={u:i for i,u in enumerate(inner)}
A=np.zeros((len(inner),len(inner)));b=np.zeros((len(inner),2))
for u in inner:
    A[idx[u],idx[u]]=G.degree(u)
    for v in G[u]:
        if v in idx:A[idx[u],idx[v]]-=1
        else:b[idx[u]]+=pos[v]
X=np.linalg.solve(A,b)
for u in inner:pos[u]=X[idx[u]]
def segint(p,q,r,s):
    def o(a,b,c):return np.sign((b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]))
    return o(p,q,r)!=o(p,q,s) and o(r,s,p)!=o(r,s,q)
def crossings(G,pos):
    E=list(G.edges);c=0
    for (a,b),(x,y) in itertools.combinations(E,2):
        if len({a,b,x,y})<4:continue
        if segint(pos[a],pos[b],pos[x],pos[y]):c+=1
    return c
print('Tutte crossings',crossings(G,pos),'stress',stress(G,pos))
L=nx.laplacian_matrix(G).toarray().astype(float);w,V=np.linalg.eigh(L);print('dodec lap eig',np.round(w,4))
sp=nx.spectral_layout(G);print('spectral crossings',crossings(G,sp),'stress',stress(G,sp))
# circular ordering crossings
rng=np.random.default_rng(1)
pp=nx.planted_partition_graph(4,20,0.5,0.03,seed=2);n=80
def circ_cross(G,order):
    pos={u:np.array([math.cos(2*math.pi*i/n),math.sin(2*math.pi*i/n)]) for i,u in enumerate(order)}
    ix={u:i for i,u in enumerate(order)};c=0;E=[tuple(sorted((ix[a],ix[b]))) for a,b in G.edges]
    E=np.array(E);a=E[:,0];b=E[:,1]
    # chords (a,b),(c,d) cross iff a<c<b<d
    c=0
    for i in range(len(E)):
        m=(a[i]<a)&(a<b[i])&(b[i]<b);c+=m.sum()
    return int(c)
rand=[circ_cross(pp,rng.permutation(n)) for _ in range(20)]
comm=sorted(pp,key=lambda u:u//20)
fv=nx.fiedler_vector(pp,seed=1);fo=sorted(pp,key=lambda u:fv[list(pp).index(u)])
print('m',pp.number_of_edges(),'random order mean',np.mean(rand),'by community',circ_cross(pp,comm),'Fiedler order',circ_cross(pp,fo),'BFS order',circ_cross(pp,list(nx.bfs_tree(pp,0))))
# community-weighted layout
def ratio(G,pos,part):
    ni=[];no=[]
    for u,v in itertools.combinations(G,2):
        d=np.linalg.norm(pos[u]-pos[v]);(ni if part[u]==part[v] else no).append(d)
    return np.mean(no)/np.mean(ni)
part={u:u//20 for u in pp}
for wgt in (1,5,20):
    H=pp.copy()
    for u,v in H.edges:H[u][v]['weight']=wgt if part[u]==part[v] else 1
    print('community weight',wgt,'inter/intra distance ratio',round(ratio(H,nx.spring_layout(H,seed=1,weight='weight',iterations=300),part),3))
# disparity filter
def disparity(G,alpha):
    keep=set()
    for u in G:
        k=G.degree(u)
        if k<2:continue
        s=sum(d['weight'] for _,_,d in G.edges(u,data=True))
        for _,v,d in G.edges(u,data=True):
            p=d['weight']/s;a=(1-p)**(k-1)
            if a<alpha:keep.add(frozenset((u,v)))
    return keep
S=nx.star_graph(4)
for i,w in zip(range(1,5),(10,1,1,1)):S[0][i]['weight']=w
S.add_edge(0,5,weight=1);print('star p',10/14,'alpha',(1-10/14)**4,'weak',(1-1/14)**4)
L=nx.les_miserables_graph();k=disparity(L,0.05)
H=nx.Graph(list(tuple(e) for e in k));print('LesMis n,m',L.number_of_nodes(),L.number_of_edges(),'disparity kept edges',len(k),'nodes',H.number_of_nodes(),'components',nx.number_connected_components(H))
ws=sorted((d['weight'] for _,_,d in L.edges(data=True)),reverse=True);th=ws[len(k)-1]
T=nx.Graph([(u,v) for u,v,d in L.edges(data=True) if d['weight']>=th]);print('global threshold',th,'edges',T.number_of_edges(),'nodes covered',T.number_of_nodes(),'components',nx.number_connected_components(T))
