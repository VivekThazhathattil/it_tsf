import sys,os;sys.path.insert(0,os.path.dirname(__file__))
import numpy as np,networkx as nx,matplotlib.pyplot as plt,figstyle as fs
m=3;n=200000
g=nx.barabasi_albert_graph(n,m,seed=1);deg=np.array([d for _,d in g.degree()])
k=np.arange(m,deg.max()+1);pk=np.bincount(deg,minlength=deg.max()+1)[m:]/n
exact=2*m*(m+1)/(k*(k+1)*(k+2.))
fig,ax=plt.subplots(figsize=(4.8,3.2))
# log bins
bins=np.unique(np.logspace(np.log10(m),np.log10(deg.max()+1),25).astype(int));h,e=np.histogram(deg,bins=bins);w=np.diff(bins)
ax.loglog(np.sqrt(bins[:-1]*bins[1:]),h/w/n,'ko',mfc='none',label='simulation (log bins)')
ax.loglog(k,exact,'r-',label='$2m(m+1)/[k(k+1)(k+2)]$');ax.loglog(k,2*m*m/k**3.,'b--',label='$2m^2k^{-3}$')
ax.set_xlabel('degree $k$');ax.set_ylabel('$P(k)$');ax.legend(fontsize=8)
fs.save(fig,'ch36_gt_bapk',params=dict(m=m,n=n,seed=1))
print('kmax',deg.max(),'m sqrt n',m*np.sqrt(n),'mean deg',deg.mean(),'P(3) sim',pk[0],'exact',exact[0],'P(4)',pk[1],exact[1],'P(10)',pk[7],exact[7])
print('sum check',exact.sum())
