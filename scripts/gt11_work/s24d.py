import numpy as np, networkx as nx, time, os, io, tracemalloc, igraph as ig, scipy.sparse as sp, sys, psutil
G=nx.karate_club_graph();nx.set_edge_attributes(G,1.0,'weight')
H=nx.Graph();H.add_edge('a','b',weight=2.5);H.add_edge('b','c',weight=1.0)
print('\n'.join(nx.generate_pajek(H)));print('\n'.join(nx.generate_gml(H)));print('\n'.join(nx.generate_adjlist(H)))
print(''.join(nx.generate_graphml(nx.convert_node_labels_to_integers(H))).count('<edge'))
import tempfile
d=tempfile.mkdtemp()
Gk=nx.karate_club_graph()
for nm,fn in (('edgelist',lambda p:nx.write_edgelist(Gk,p,data=False)),('adjlist',lambda p:nx.write_adjlist(Gk,p)),('gml',lambda p:nx.write_gml(Gk,p,stringizer=str)),('graphml',lambda p:nx.write_graphml(Gk,p)),('gexf',lambda p:nx.write_gexf(Gk,p)),('pajek',lambda p:nx.write_pajek(Gk,p))):
    try:
        p=os.path.join(d,nm);fn(p);print(nm,os.path.getsize(p))
    except Exception as e:print(nm,'ERR',e)
p=os.path.join(d,'x.net');nx.write_pajek(nx.karate_club_graph(),p);R=nx.read_pajek(p);print('read_pajek type',type(R).__name__)
# larger graph formats
Gb=nx.barabasi_albert_graph(20000,3,seed=1)
for nm,fn in (('edgelist',lambda p:nx.write_edgelist(Gb,p,data=False)),('graphml',lambda p:nx.write_graphml(Gb,p)),('gml',lambda p:nx.write_gml(Gb,p,stringizer=str))):
    p=os.path.join(d,nm+'b');fn(p);print('BA 20000/',Gb.number_of_edges(),nm,os.path.getsize(p))
A=nx.to_scipy_sparse_array(Gb,format='csr');print('CSR bytes',A.data.nbytes+A.indices.nbytes+A.indptr.nbytes,'dtype',A.indices.dtype,A.data.dtype)
# timings
n,m=200000,3
t0=time.perf_counter();Gn=nx.barabasi_albert_graph(n,m,seed=1);tb=time.perf_counter()-t0
edges=list(Gn.edges)
def mem(f):
    tracemalloc.start();x=f();c,p=tracemalloc.get_traced_memory();tracemalloc.stop();return x,c
(GnX,cn)=mem(lambda:nx.Graph(edges))
(Gi,ci)=mem(lambda:ig.Graph(n=n,edges=edges))
(Asp,cs)=mem(lambda:sp.csr_matrix((np.ones(2*len(edges),dtype=np.int8),(np.r_[[e[0] for e in edges],[e[1] for e in edges]],np.r_[[e[1] for e in edges],[e[0] for e in edges]])),shape=(n,n)))
print('n',n,'m',len(edges),'python-traced MB: networkx',cn/1e6,'| igraph (C heap not traced)',ci/1e6,'| scipy csr',cs/1e6,'| csr real bytes',(Asp.data.nbytes+Asp.indices.nbytes+Asp.indptr.nbytes)/1e6)
def T(f):
    t0=time.perf_counter();f();return round(time.perf_counter()-t0,3)
rows={}
rows['build']=(T(lambda:nx.Graph(edges)),T(lambda:ig.Graph(n=n,edges=edges)))
rows['components']=(T(lambda:list(nx.connected_components(GnX))),T(lambda:Gi.connected_components()))
src=list(range(50))
rows['BFS from 50 sources']=(T(lambda:[nx.single_source_shortest_path_length(GnX,s) for s in src]),T(lambda:Gi.distances(source=src)))
rows['transitivity']=(T(lambda:nx.transitivity(GnX)),T(lambda:Gi.transitivity_undirected()))
rows['pagerank']=(T(lambda:nx.pagerank(GnX,tol=1e-8)),T(lambda:Gi.pagerank()))
sm=nx.barabasi_albert_graph(2000,3,seed=2);sg=ig.Graph.from_networkx(sm)
rows['betweenness n=2000']=(T(lambda:nx.betweenness_centrality(sm)),T(lambda:sg.betweenness()))
for k,v in rows.items():print(k,'networkx %.3f s, igraph %.3f s, ratio %.1f'%(v[0],v[1],v[0]/max(v[1],1e-9)))
# triangle counting ops
for n in (20000,200000):
    Gt=nx.barabasi_albert_graph(n,3,seed=1);k=np.array([d for _,d in Gt.degree()]);mm=Gt.number_of_edges()
    wedges=int((k*(k-1)//2).sum());minsum=sum(min(Gt.degree(u),Gt.degree(v)) for u,v in Gt.edges)
    print('n',n,'m',mm,'wedges',wedges,'sum min deg over edges',minsum,'m^1.5',mm**1.5,'kmax',k.max())
