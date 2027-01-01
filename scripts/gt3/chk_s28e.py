import numpy as np, networkx as nx, sympy as sp, itertools, scipy.sparse as ssp, time, sys
np.set_printoptions(precision=4,suppress=True,linewidth=150)
g=nx.random_regular_graph(3,2000,seed=1);w=np.linalg.eigvalsh(nx.to_numpy_array(g));print('3-reg: lam1',w[-1],'second',w[-2],'min',w[0],'2sqrt2',2*np.sqrt(2))
# trees
pos=[];
for s in range(50):
    T=nx.random_labeled_tree(12,seed=s) if hasattr(nx,'random_labeled_tree') else nx.random_tree(12,seed=s)
    e=np.linalg.eigvalsh(np.array(nx.floyd_warshall_numpy(T)));pos.append(((e>1e-9).sum(),(e<-1e-9).sum()))
print('tree dist eig signs set',set(pos))
# memory
n=100000;m=500000;rng=np.random.default_rng(0);r=rng.integers(0,n,m);c=rng.integers(0,n,m);keep=r!=c;r,c=r[keep],c[keep]
A=ssp.coo_matrix((np.ones(len(r)),(r,c)),shape=(n,n));A=((A+A.T)>0).astype(np.float64).tocsr();print('nnz',A.nnz,'CSR bytes',A.data.nbytes+A.indices.nbytes+A.indptr.nbytes,'dense float64 bytes',n*n*8,'dense bits',n*n/8)
x=np.ones(n);t=time.time();[A@x for _ in range(100)];print('spmv ms',(time.time()-t)*10)
# HH wrong variant: connect to smallest
def hh_small(seq):
    s=sorted(seq,reverse=True)
    while s and s[0]>0:
        d=s.pop(0)
        if d>len(s):return False
        idx=sorted(range(len(s)),key=lambda i:s[i])  # smallest first
        pos=[i for i in idx if s[i]>0][:d]
        if len(pos)<d: return False
        for i in pos: s[i]-=1
        s.sort(reverse=True)
    return True
bad=0;tot=0;ex=None
for n in range(1,9):
    for seq in itertools.combinations_with_replacement(range(n),n):
        if nx.is_graphical(list(seq)):
            tot+=1
            if not hh_small(seq): 
                bad+=1; ex=ex or seq
print('smallest-first fails on',bad,'of',tot,'graphical seqs; example',ex)
# matrix tree K23, weighted triangle
K=nx.complete_bipartite_graph(2,3);L=nx.laplacian_matrix(K).toarray();print('K23 trees',round(np.linalg.det(L[1:,1:])),2**2*3)
a,b,cc=sp.symbols('a b cc');L=sp.Matrix([[a+b,-a,-b],[-a,a+cc,-cc],[-b,-cc,b+cc]]);print('weighted triangle',sp.factor(L[1:,1:].det()),sp.expand(L[1:,1:].det()))
# Reff via forests: triangle unit weights R=2/3
Lt=nx.laplacian_matrix(nx.complete_graph(3)).toarray().astype(float);Lp=np.linalg.pinv(Lt);print('R01',Lp[0,0]+Lp[1,1]-2*Lp[0,1])
# char poly directed
x=sp.symbols('x');Ad=sp.Matrix([[0,1,0,0],[0,0,1,0],[1,0,0,1],[0,1,0,0]]);print('charpoly',sp.factor(Ad.charpoly(x).as_expr()))
# power iteration with bipartite
Ab=nx.to_numpy_array(nx.star_graph(3));v=np.array([1.,0,0,0]);
for k in range(1,7): v=Ab@v;print(k,v/np.linalg.norm(v))
v=np.array([1.,0,0,0]);Ash=Ab+np.eye(4)
for k in range(30): v=Ash@v;v/=np.linalg.norm(v)
print('shifted',v, 'perron',np.array([np.sqrt(3),1,1,1])/np.sqrt(6))
# Laplacian identities
g=nx.gnp_random_graph(15,.3,seed=3);Lm=nx.laplacian_matrix(g).toarray().astype(float);d=np.array([x for _,x in g.degree()]);print('trace',np.trace(Lm),2*g.number_of_edges(),'tr L^2',np.trace(Lm@Lm),(d**2).sum()+d.sum())
# monotone: adding edge
mon=True
for s in range(100):
    g=nx.gnp_random_graph(12,.3,seed=s);nn=[(u,v) for u in g for v in g if u<v and not g.has_edge(u,v)]
    if not nn: continue
    h=g.copy();h.add_edge(*nn[0]);w1=np.linalg.eigvalsh(nx.laplacian_matrix(g).toarray().astype(float));w2=np.linalg.eigvalsh(nx.laplacian_matrix(h).toarray().astype(float));mon&=bool(np.all(w2>=w1-1e-9)) and bool(np.all(w2[:-1]<=w1[1:]+1e-9)) if False else bool(np.all(w2>=w1-1e-9))
print('edge-add monotone',mon)
Gk=nx.petersen_graph();w=np.linalg.eigvalsh(nx.laplacian_matrix(Gk).toarray().astype(float));wc=np.linalg.eigvalsh(nx.laplacian_matrix(nx.complement(Gk)).toarray().astype(float));print('Pet',w,'compl',wc,'10-w reversed',np.sort(10-w[1:]))
# config model 2-regular
for sd in range(4):
    gg=nx.Graph(nx.configuration_model([2]*20000,seed=sd));print('2-regular largest comp frac',len(max(nx.connected_components(gg),key=len))/20000)
# scale-free truncated fc
for gam in [2.5,3.5]:
    for N in [10**3,10**4,10**6]:
        kmin=3;kmax=int(kmin*N**(1/(gam-1)));kmax=min(kmax,N-1);k=np.arange(kmin,kmax+1);p=k**(-gam);p/=p.sum();kap=(k*k*p).sum()/(k*p).sum();print('gamma',gam,'N',N,'kmax',kmax,'kappa',round(kap,2),'fc',round(1-1/(kap-1),4))
# Cayley decode edges
def dec(seq,n):
    import heapq
    deg=[1]*n
    for s in seq: deg[s]+=1
    ed=[];lv=[i for i in range(n) if deg[i]==1];heapq.heapify(lv)
    for s in seq:
        l=heapq.heappop(lv);ed.append((l,s));deg[s]-=1
        if deg[s]==1: heapq.heappush(lv,s)
    ed.append(tuple(heapq.nsmallest(2,lv)));return ed
print(dec([3,3,0,4],6),dec([2,2,5,1],6))
# six-net katz
