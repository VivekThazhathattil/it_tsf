import sys,os;sys.path.insert(0,os.path.dirname(__file__))
import numpy as np,networkx as nx,matplotlib.pyplot as plt,figstyle as fs
rng=np.random.default_rng(1);n=2000;p=0.05
A=nx.to_numpy_array(nx.fast_gnp_random_graph(n,p,seed=2));ev=np.linalg.eigvalsh(A);bulk=ev[:-1]
s=np.sqrt(n*p*(1-p));x=np.linspace(-2*s,2*s,400)
ba=nx.barabasi_albert_graph(n,3,seed=3);evb=np.linalg.eigvalsh(nx.to_numpy_array(ba))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.0))
ax[0].hist(bulk,bins=60,density=True,color='0.75')
ax[0].plot(x,np.sqrt(4*s*s-x**2)/(2*np.pi*s*s),'r--')
ax[0].set_xlabel('eigenvalue $\\lambda$ of $A$');ax[0].set_ylabel('density $\\rho(\\lambda)$');
ax[0].set_xlim(-25,25);fig.subplots_adjust(wspace=0.4)
ax[1].hist(evb[:-1],bins=60,density=True,color='0.75')
ax[1].set_xlabel('eigenvalue $\\lambda$ of $A$');ax[1].set_ylabel('density $\\rho(\\lambda)$');
fs.save(fig,'ch35_gt_spectra',params=dict(n=n,p=p,seeds=[2,3]))
print('ER lam1',ev[-1],'bulk max',bulk.max(),'radius',2*s,'BA lam1',evb[-1],'sqrt(kmax)',np.sqrt(max(d for _,d in ba.degree())),'BA second',evb[-2],'bulk min',evb[0])
