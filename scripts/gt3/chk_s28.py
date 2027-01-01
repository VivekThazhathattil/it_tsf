import numpy as np, networkx as nx, itertools, math, random
np.set_printoptions(precision=4,suppress=True,linewidth=150)
# Euler: Konigsberg
M=nx.MultiGraph([('A','B'),('A','B'),('A','C'),('A','C'),('A','D'),('B','D'),('C','D')])
print('konigsberg degrees',dict(M.degree()),nx.is_eulerian(M),nx.has_eulerian_path(M))
H=nx.house_graph();print('house',dict(H.degree()),nx.is_eulerian(H),nx.has_eulerian_path(H))
print('K5 eulerian',nx.is_eulerian(nx.complete_graph(5)),'K4',nx.is_eulerian(nx.complete_graph(4)),'K33',nx.is_eulerian(nx.complete_bipartite_graph(3,3)))
# fraction of random graphs eulerian
cnt=sum(nx.is_eulerian(g) for g in (nx.gnp_random_graph(8,.6,seed=s) for s in range(2000)) if nx.is_connected(g));print('eulerian among 2000 G(8,.6) connected',cnt)
# Euler formula
for name,g in [('cube',nx.hypercube_graph(3)),('K4',nx.complete_graph(4)),('octa',nx.octahedral_graph()),('icosa',nx.icosahedral_graph()),('dodeca',nx.dodecahedral_graph())]:
    ok,emb=nx.check_planarity(g);V=g.number_of_nodes();Ed=g.number_of_edges()
    # faces
    seen=set();F=0
    for u,v in emb.edges():
        if (u,v) not in seen:
            f=emb.traverse_face(u,v,mark_half_edges=seen);F+=1
    print(name,ok,V,Ed,F,V-Ed+F, 'min deg',min(d for _,d in g.degree()))
print('Petersen planar',nx.check_planarity(nx.petersen_graph())[0])
# Petersen contains K33 subdivision: delete an edge? contracting; check K5 minor by contracting perfect matching
P=nx.petersen_graph(); 
# contract the 5 spokes (outer-inner)
Pc=P.copy()
for i in range(5): Pc=nx.contracted_nodes(Pc,i,i+5,self_loops=False)
print('Petersen/spokes = K5?',nx.is_isomorphic(nx.Graph(Pc),nx.complete_graph(5)))
print('Petersen max degree',max(dict(P.degree()).values()),'so no subdivision of K5 (needs deg 4)')
# find K33 subdivision in Petersen: remove one vertex?? P minus edge? test: P minus a vertex -> subdivision of K33?
Pm=P.copy();Pm.remove_node(0);print('P-v nodes',len(Pm),'edges',Pm.number_of_edges(),'planar',nx.check_planarity(Pm)[0])
# Menger
G=nx.petersen_graph();print('Petersen kappa',nx.node_connectivity(G),'lambda',nx.edge_connectivity(G))
G=nx.hypercube_graph(4);print('Q4 kappa',nx.node_connectivity(G),'paths between 0000 and 1111',len(list(nx.node_disjoint_paths(G,(0,0,0,0),(1,1,1,1)))))
G=nx.barbell_graph(4,0);print('barbell kappa',nx.node_connectivity(G),'lambda',nx.edge_connectivity(G),'delta',min(dict(G.degree()).values()))
# example for Menger where kappa<lambda<delta
G=nx.Graph();G.add_edges_from(itertools.combinations(range(5),2));G.add_edges_from(itertools.combinations(range(4,9),2));print('two K5 sharing a vertex: kappa',nx.node_connectivity(G),'lambda',nx.edge_connectivity(G),'delta',min(dict(G.degree()).values()))
# Hall: random check, Konig
random.seed(3)
def hall(Bg,X):
    for r in range(1,len(X)+1):
        for U in itertools.combinations(X,r):
            if len(set().union(*[set(Bg[u]) for u in U]))<r: return False
    return True
agree=0;tot=0;konig_ok=0
for t in range(300):
    Bg=nx.bipartite.random_graph(6,6,0.3,seed=t);X=list(range(6))
    if any(Bg.degree(x)==0 for x in X): h=False
    else: h=hall(Bg,X)
    mt=nx.bipartite.maximum_matching(Bg,top_nodes=X);msz=len(mt)//2
    tot+=1;agree+=(h==(msz==6))
    vc=nx.bipartite.to_vertex_cover(Bg,mt,top_nodes=X);konig_ok+=(len(vc)==msz)
print('hall vs matching agree',agree,tot,'konig',konig_ok)
# K-regular bipartite
Rb=nx.random_regular_graph(3,5*2,seed=4);
print('triangle: max matching',len(nx.max_weight_matching(nx.cycle_graph(3),maxcardinality=True)),'min vertex cover 2')
# Cayley via Prufer
def prufer_decode(seq,n):
    deg=[1]*n
    for s in seq: deg[s]+=1
    edges=[]
    import heapq
    leaves=[i for i in range(n) if deg[i]==1];heapq.heapify(leaves)
    for s in seq:
        l=heapq.heappop(leaves);edges.append((l,s));deg[s]-=1
        if deg[s]==1: heapq.heappush(leaves,s)
    u=heapq.heappop(leaves);v=heapq.heappop(leaves);edges.append((u,v));return edges
for n in [4,5,6]:
    trees=set()
    for seq in itertools.product(range(n),repeat=n-2):
        T=nx.Graph(prufer_decode(seq,n));assert nx.is_tree(T) and len(T)==n
        trees.add(frozenset(frozenset(e) for e in T.edges()))
    print('n',n,'labelled trees',len(trees),n**(n-2))
n=6;T=nx.Graph(prufer_decode([0,0,0,3],6));print('Prufer seq (0,0,0,3) ->',sorted(T.edges()),'deg of 0',T.degree(0), 'expected 1+3=4')
print('nx prufer',nx.to_prufer_sequence(nx.Graph(prufer_decode([2,2,5,1],6))))
# degree sequence formula: number of labelled trees with degrees d_i = (n-2)!/prod (d_i-1)!
n=6;dd=[3,2,2,1,1,1];cnt=0
for seq in itertools.product(range(n),repeat=n-2):
    if all(seq.count(i)==dd[i]-1 for i in range(n)): cnt+=1
print('trees with degs',dd,cnt,math.factorial(n-2)//np.prod([math.factorial(x-1) for x in dd]))
print('stars: n; paths n!/2',[n for n in [6]],math.factorial(6)//2)
# Erdos-Gallai & Havel-Hakimi
def eg(seq):
    s=sorted(seq,reverse=True);n=len(s)
    if sum(s)%2: return False
    for k in range(1,n+1):
        if sum(s[:k])>k*(k-1)+sum(min(x,k) for x in s[k:]): return False
    return True
def hh(seq):
    s=sorted(seq,reverse=True)
    while s and s[0]>0:
        d=s.pop(0)
        if d>len(s): return False
        for i in range(d):
            s[i]-=1
            if s[i]<0: return False
        s.sort(reverse=True)
    return True
bad=0;cnt=0
for n in range(1,8):
    for seq in itertools.combinations_with_replacement(range(n),n):
        cnt+=1;a=eg(seq);b=hh(seq);c=nx.is_graphical(list(seq));bad+= not(a==b==c)
print('EG=HH=nx sequences',cnt,'bad',bad)
for s in [(3,3,3,1),(4,4,4,1,1),(5,5,4,3,2,2,1),(3,3,1,1),(4,3,3,2,2,2,1,1)]: print(s,eg(s),hh(s),nx.is_graphical(list(s)))
# count graphical sequences n=1..7
print('graphical seqs (sorted) n=1..8',[sum(eg(sq) for sq in itertools.combinations_with_replacement(range(n),n)) for n in range(1,9)])
# HH trace for (5,5,4,3,2,2,1)? nongraphical; show (4,3,3,2,2,2,1,1) trace
s=[4,3,3,2,2,2,1,1]
while s and s[0]>0:
    d=s.pop(0);
    for i in range(d): s[i]-=1
    s.sort(reverse=True);print(s)
# number of non-isomorphic realizations of (3,3,2,2,2)? count graphs with degree seq via enumeration n=6
from networkx.generators.atlas import graph_atlas_g
for target in [(2,2,2,1,1,0),(3,3,2,2,1,1),(2,2,2,2,2,2),(3,3,3,3,2,2)]:
    c=sum(1 for g in graph_atlas_g() if len(g)==len(target) and tuple(sorted((d for _,d in g.degree()),reverse=True))==target)
    print('non-iso realizations',target,c)
