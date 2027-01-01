import numpy as np, networkx as nx, figstyle as fs
import matplotlib.pyplot as plt
rng=np.random.default_rng(1);G=nx.karate_club_graph();A=nx.to_numpy_array(G)+np.eye(34);D=A.sum(1);S=A/np.sqrt(np.outer(D,D))
ev=np.sort(np.linalg.eigvalsh(S));u=np.sqrt(D)/np.linalg.norm(np.sqrt(D));X=rng.normal(size=(34,1));H=X.copy();e=[];ks=np.arange(0,41)
for k in ks: e.append(np.linalg.norm(H-u[:,None]*(u@H))/np.linalg.norm(X));H=S@H
fig,ax=plt.subplots();ax.semilogy(ks,e,'ko-',ms=3,label='measured');ax.semilogy(ks,e[0]*ev[-2]**ks,'r--',label=r'bound $\lambda_2^k$')
ax.set_xlabel('number of graph-convolution layers $k$');ax.set_ylabel('distance from smooth part');ax.legend();fs.save(fig,'ch34_ml_gcnsmooth',params=dict(graph='karate',lam2=float(ev[-2])))
