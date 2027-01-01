import numpy as np, figstyle as fs
from scipy.sparse.csgraph import connected_components
from scipy.sparse import csr_matrix
from scipy.spatial import cKDTree
rng=np.random.default_rng(11)
def conn(n,r,tor=False):
    X=rng.random((n,2)); t=cKDTree(X,boxsize=1.0 if tor else None); pr=t.query_pairs(r,output_type='ndarray')
    A=csr_matrix((np.ones(len(pr)),(pr[:,0],pr[:,1])),shape=(n,n)); return connected_components(A,directed=False)[0]==1, X, pr
fig,ax=fs.plt.subplots(1,3,figsize=(12,3.5))
n=150; r=np.sqrt((np.log(n)+3)/(np.pi*n)); ok,X,pr=conn(n,r)
for i,j in pr: ax[0].plot(X[[i,j],0],X[[i,j],1],'-',color='0.6',lw=0.5)
ax[0].plot(X[:,0],X[:,1],'ko',ms=2.5); ax[0].set_aspect('equal'); ax[0].set_xlabel('$x$'); ax[0].set_ylabel('$y$'); print('n=150 r=',r,ok)
cs=np.linspace(-3,6,19)
for nn,c,mk in [(100,'r','o'),(400,'b','s')]:
    pc=[np.mean([conn(nn,np.sqrt((np.log(nn)+cc)/(np.pi*nn)),True)[0] for _ in range(400)]) for cc in cs]
    ax[1].plot(cs,pc,color=c,marker=mk,ms=3,ls='',label='simulation (torus), $n=%d$'%nn)
ax[1].plot(cs,np.exp(-np.exp(-cs)),'k-',label=r'$\exp(-e^{-c})$'); ax[1].set_xlabel(r'$c$ in $\pi r^2 n=\log n+c$'); ax[1].set_ylabel('P(connected)'); ax[1].legend()
n=np.logspace(1,5,50)
ax[2].loglog(n,1/np.sqrt(n*np.log(n)),'r-',label=r'random placement: $1/\sqrt{n\log n}$')
ax[2].loglog(n,1/np.sqrt(n),'b--',label=r'optimal placement: $1/\sqrt{n}$')
ax[2].loglog(n,1/n,'k:',label=r'$1/n$ (sum capacity fixed)'); ax[2].set_xlabel('number of nodes $n$'); ax[2].set_ylabel(r'per-node rate $\lambda/W$ (a.u.)'); ax[2].legend(fontsize=7.5)
fs.save(fig,'ch19_gk',params=dict(note='left: n=150, pi r^2 n=log n+3; mid: Monte Carlo 400 trials'))
