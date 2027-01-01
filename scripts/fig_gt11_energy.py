import os, sys, numpy as np, networkx as nx
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, matplotlib.pyplot as plt
from scipy.linalg import solve_continuous_lyapunov
ns=np.arange(2,13);E=[]
for n in ns:
    A=-(nx.laplacian_matrix(nx.path_graph(n)).toarray()+np.eye(n));B=np.zeros((n,1));B[0]=1;W=solve_continuous_lyapunov(A,-B@B.T);x=np.zeros(n);x[-1]=1;E.append(x@np.linalg.solve(W,x))
fig,ax=plt.subplots(figsize=(4.8,3.2));ax.semilogy(ns,E,'ko-',ms=4);ax.set_xlabel(r'number of nodes $n$ of the chain');ax.set_ylabel('minimum control energy')
sl=np.polyfit(ns[3:],np.log(E[3:]),1);print('energy grows by factor',np.exp(sl[0]),'per added node')
fs.save(fig,'ch36_gt_energy',params={'path graph, A=-(L+I), single driver at node 1, target e_n, infinite-horizon Gramian'})
