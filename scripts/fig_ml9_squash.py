"""ml9: over-squashing on a binary tree: weight of the 2^r leaves in the root output after r mean-aggregation layers."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, networkx as nx, figstyle as fs, matplotlib.pyplot as plt
rs=np.arange(1,11); tot=[]; one=[]
for r in rs:
    T=nx.balanced_tree(2,int(r)); A=nx.to_numpy_array(T)+np.eye(len(T)); P=A/A.sum(1,keepdims=True); Pk=np.linalg.matrix_power(P,int(r)); lv=[v for v in T if T.degree(v)==1]
    tot.append(Pk[0,lv].sum()); one.append(Pk[0,lv[0]])
fig,ax=plt.subplots(figsize=(4.6,3.2)); ax.semilogy(rs,tot,'ko',label='total weight of all $2^r$ leaves'); ax.semilogy(rs,one,'bs',label='one leaf')
ax.semilogy(rs,4/3*2.0**(-rs),'r--',label=r'$\frac{4}{3}\,2^{-r}$'); ax.semilogy(rs,1/(3*4.0**(rs-1)),'c:',label=r'$1/(3\cdot4^{r-1})$')
ax.set_xlabel('tree depth $r$ = number of layers'); ax.set_ylabel('weight in root output $(P^r)_{\\mathrm{root},\\cdot}$'); ax.legend(); fs.save(fig,'ch34_ml_squash',params=dict(depths=list(map(int,rs))))
