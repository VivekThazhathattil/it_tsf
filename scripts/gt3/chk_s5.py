import numpy as np, networkx as nx, sympy as sp, scipy.linalg as sl
np.set_printoptions(precision=4,suppress=True,linewidth=150)
E=[(0,1),(0,2),(1,2),(1,3),(2,4),(3,4),(3,5),(4,5)]
G=nx.Graph(E); n=6; A=nx.to_numpy_array(G,nodelist=range(6)); d=A.sum(1); D=np.diag(d); L=D-A
B=np.zeros((6,8))
for k,(i,j) in enumerate(E): B[i,k]=1;B[j,k]=-1
print('A',A.astype(int)); print('d',d)
print('L=BB^T',np.allclose(L,B@B.T)); Q=D+A; print('Q=|B||B|^T',np.allclose(Q,abs(B)@abs(B).T))
print('rank B',np.linalg.matrix_rank(B),'eigL',np.linalg.eigvalsh(L))
print('eigQ',np.linalg.eigvalsh(Q))
Ls=np.eye(6)-np.diag(d**-.5)@A@np.diag(d**-.5); print('eig Lsym',np.linalg.eigvalsh(Ls))
P=np.diag(1/d)@A; print('eig P',np.sort(np.linalg.eigvals(P).real)[::-1]); print('P',np.round(P,3))
pi=d/d.sum(); print('pi P=pi',np.allclose(pi@P,pi),pi)
# cycle space dimension
print('m-n+1',8-6+1, 'null B^T? dim ker B =',8-np.linalg.matrix_rank(B))
# distance matrix of trees
for nn in range(2,9):
    T=nx.path_graph(nn); Dm=np.array(nx.floyd_warshall_numpy(T)); T2=nx.star_graph(nn-1); D2=np.array(nx.floyd_warshall_numpy(T2))
    print(nn,round(np.linalg.det(Dm)),round(np.linalg.det(D2)),(-1)**(nn-1)*(nn-1)*2**(nn-2))
Dm=np.array(nx.floyd_warshall_numpy(G));print('dist',Dm.astype(int),'eig',np.linalg.eigvalsh(Dm),'det',np.linalg.det(Dm))
# Graham-Pollak: distance matrix has exactly one positive eigenvalue
for g in [nx.petersen_graph(),nx.cycle_graph(7),nx.erdos_renyi_graph(12,.4,seed=1)]:
    if nx.is_connected(g):
        e=np.linalg.eigvalsh(np.array(nx.floyd_warshall_numpy(g)));print('pos eig count',(e>1e-9).sum(), 'n',len(g))
# trace/4-cycles
G2=nx.karate_club_graph(); A2=nx.to_numpy_array(G2); d2=A2.sum(1); m2=d2.sum()/2
t4=np.trace(np.linalg.matrix_power(A2,4)); 
# count C4 by brute force: sum over pairs C(common,2)/2
C4=sum( (int(A2[i]@A2[j])*(int(A2[i]@A2[j])-1)//2) for i in range(34) for j in range(i+1,34))//2
print('karate tr A4',t4,'C4 brute',C4,'formula',(t4-2*(d2**2).sum()+2*m2)/8)
print('K4 check', np.trace(np.linalg.matrix_power(nx.to_numpy_array(nx.complete_graph(4)),4)))
print('six-net tr A^k', [round(np.trace(np.linalg.matrix_power(A,k))) for k in range(1,7)], 'C4 net', (np.trace(np.linalg.matrix_power(A,4))-2*(d**2).sum()+2*8)/8)
# C4 in six network: list
print([c for c in nx.simple_cycles(G,length_bound=4) if len(c)==4])
# generating function
print('total walks (I-zA)^-1 at z=0.2',np.ones(6)@np.linalg.inv(np.eye(6)-0.2*A)@np.ones(6))
