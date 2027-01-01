import numpy as np, networkx as nx, sympy as sp
np.set_printoptions(precision=4,suppress=True,linewidth=150)
# directed
Dg=nx.DiGraph([(0,1),(1,2),(2,0),(2,3),(3,1)]); A=nx.to_numpy_array(Dg,nodelist=range(4)); print(A.astype(int))
print('eig A',np.linalg.eigvals(A)); print('out',A.sum(1),'in',A.sum(0))
Lout=np.diag(A.sum(1))-A; print('Lout eig',np.linalg.eigvals(Lout))
# directed path nilpotent
n=5; N=np.diag(np.ones(n-1),1); M=sp.Matrix(N.astype(int)); print('nilp eig',np.linalg.eigvals(N), 'rank N',np.linalg.matrix_rank(N), 'Jordan',M.jordan_form()[1].tolist()[0])
print('dim ker (N-0I)',n-np.linalg.matrix_rank(N))
# defective but walks: (A^k)
# directed cycle + chord?
# signed: balanced triangle vs unbalanced
def signed(edges,n):
    A=np.zeros((n,n))
    for i,j,s in edges: A[i,j]=A[j,i]=s
    Lb=np.diag(abs(A).sum(1))-A; return A,Lb
for name,ed in [('balanced (+,+,+)',[(0,1,1),(1,2,1),(0,2,1)]),('unbalanced (+,+,-)',[(0,1,1),(1,2,1),(0,2,-1)]),('balanced (+,-,-)',[(0,1,1),(1,2,-1),(0,2,-1)]),('all neg triangle',[(0,1,-1),(1,2,-1),(0,2,-1)])]:
    A,Lb=signed(ed,3); print(name,np.linalg.eigvalsh(Lb),'adj',np.linalg.eigvalsh(A))
# signed net random: min eigenvalue vs frustration
import itertools
A,Lb=signed([(0,1,1),(1,2,1),(2,3,1),(3,0,-1),(0,2,1)],4); print('K? 4node',np.linalg.eigvalsh(Lb))
# frustration index brute
def frust(A):
    n=len(A);best=10**9
    for s in itertools.product([1,-1],repeat=n):
        s=np.array(s);bad=sum(1 for i in range(n) for j in range(i+1,n) if A[i,j]!=0 and A[i,j]*s[i]*s[j]<0);best=min(best,bad)
    return best
print('frustration',frust(A))
# spectra: ER, BA, known
for name,g in [('K6',nx.complete_graph(6)),('C8',nx.cycle_graph(8)),('P5',nx.path_graph(5)),('star5',nx.star_graph(4)),('Q3',nx.hypercube_graph(3)),('Petersen',nx.petersen_graph()),('K33',nx.complete_bipartite_graph(3,3))]:
    print(name,np.round(np.linalg.eigvalsh(nx.to_numpy_array(g)),4), 'L:',np.round(np.linalg.eigvalsh(nx.laplacian_matrix(g).toarray().astype(float)),4))
print('P5 theory 2cos(k pi/6)',np.sort(2*np.cos(np.arange(1,6)*np.pi/6)))
# ER semicircle
nn=2000;p=0.05
g=nx.fast_gnp_random_graph(nn,p,seed=2);Aer=nx.to_numpy_array(g);ev=np.linalg.eigvalsh(Aer);
print('ER lam1',ev[-1],'np',nn*p+(1-p),'second',ev[-2],'edge 2sqrt(np(1-p))',2*np.sqrt(nn*p*(1-p)))
# multiplicity: regular graph eigenvalue k multiplicity = components
g=nx.disjoint_union(nx.cycle_graph(5),nx.cycle_graph(7)); e=np.linalg.eigvalsh(nx.to_numpy_array(g)); print('2C: mult of 2',(abs(e-2)<1e-9).sum())
# spectral radius bounds on random graphs
rng=np.random.default_rng(0);viol=0
for t in range(500):
    g=nx.gnp_random_graph(30,rng.uniform(.1,.6),seed=int(rng.integers(1e9)))
    if g.number_of_edges()==0: continue
    A_=nx.to_numpy_array(g);l1=np.linalg.eigvalsh(A_)[-1];d_=A_.sum(1)
    ok= d_.mean()-1e-9<=l1<=d_.max()+1e-9 and l1>=np.sqrt((d_**2).mean())-1e-9 and l1>=np.sqrt(d_.max())-1e-9
    viol+= (not ok)
print('violations',viol)
# star: l1 vs bounds
s=nx.star_graph(9);As=nx.to_numpy_array(s);print('star9: l1',np.linalg.eigvalsh(As)[-1],'avg deg',As.sum()/10,'dmax',9,'sqrt dmax',3)
# max over edges bound: l1 <= max_{ij in E} sqrt(d_i d_j)
# nonneg reducible counterexample
R=np.array([[1,1],[0,1]]);print('reducible',np.linalg.eig(R))
# periodic
C=np.array([[0,1],[1,0]]);print('periodic eig',np.linalg.eigvals(C))
# eigenvector properties: path Laplacian cosines
nP=8;Lp=nx.laplacian_matrix(nx.path_graph(nP)).toarray().astype(float);w,V=np.linalg.eigh(Lp)
k=np.arange(nP); th=np.pi*np.arange(nP)/nP
print('path lam theory',np.allclose(w,2-2*np.cos(th)))
v1=np.cos(np.pi*1*(k+.5)/nP);v1/=np.linalg.norm(v1);print('cos eigvec match',np.allclose(abs(V[:,1]),abs(v1)),np.round(V[:,1]*np.sign(V[0,1]),3))
# Fiedler vector nodal domains on random connected graph
cnt=0;tot=0
for t in range(200):
    g=nx.gnp_random_graph(25,.15,seed=t)
    if not nx.is_connected(g): continue
    w,V=np.linalg.eigh(nx.laplacian_matrix(g).toarray().astype(float));f=V[:,1]
    pos=[i for i in g if f[i]>1e-9];neg=[i for i in g if f[i]<-1e-9]
    tot+=1; cnt+= nx.is_connected(g.subgraph(pos)) if pos else True
    cnt2=0
print('Fiedler positive set connected: ',cnt,'/',tot)
# adjacency eigvec of 2nd eigenvalue can have >2 nodal domains? not needed
# bipartite sign flip
g=nx.complete_bipartite_graph(2,3);Ab=nx.to_numpy_array(g);w,V=np.linalg.eigh(Ab);print('K23 eig',w); sgn=np.array([1,1,-1,-1,-1]);print('flip',np.allclose(Ab@(sgn*V[:,-1]),-w[-1]*sgn*V[:,-1]))
