"""nb4: ring of unidirectionally coupled maps: transfer entropy and predictability improvement vs node distance."""
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
from scipy.spatial import cKDTree
mu=1.9;f=lambda x:1-mu*np.abs(x);M=12;eps=0.3;N=60000;burn=2000;nb=6
rng=np.random.default_rng(3);X=np.empty((N+burn,M));X[0]=rng.uniform(-.5,.5,M)
for n in range(N+burn-1):
    fx=f(X[n]);X[n+1]=(1-eps)*fx+eps*np.roll(fx,1)   # node i driven by node i-1
X=X[burn:]
edges=np.quantile(X.ravel(),np.linspace(0,1,nb+1)[1:-1])
def te(a,b):
    A=np.digitize(a,edges);B=np.digitize(b,edges);c=np.zeros((nb,nb,nb));np.add.at(c,(B[1:],A[:-1],B[:-1]),1);p=c/c.sum()
    pb0=p.sum((0,1));pb1b0=p.sum(1);pab0=p.sum(0)
    with np.errstate(divide='ignore',invalid='ignore'):return np.nansum(p*np.log2(p*pb0[None,None,:]/(pb1b0[:,None,:]*pab0[None,:,:])))
def mse(feat,target,k=8):
    tree=cKDTree(feat);d,idx=tree.query(feat,k=k+1);pred=target[idx[:,1:]].mean(1);return np.mean((pred-target)**2)
def pi(a,b):   # predictability improvement of b_{n+1} when a_n is added to b_n
    t=b[1:];e1=mse(b[:-1,None],t);e2=mse(np.c_[b[:-1],a[:-1]],t);return np.log(e1/e2)
dist=[1,2,3,4];res=[]
for d in dist:
    i=6;src=(i-d)%M
    r=(te(X[:,src],X[:,i]),te(X[:,i],X[:,src]),pi(X[:,src],X[:,i]),pi(X[:,i],X[:,src]));res.append(r)
    print(f'd={d} TE fwd={r[0]:.4f} back={r[1]:.4f}  PI fwd={r[2]:.4f} back={r[3]:.4f}',flush=True)
res=np.array(res)
fig,ax=plt.subplots(1,2,figsize=(7.2,3))
for j,(l,s) in enumerate([('forward (along coupling)','-o'),('backward','--s')]):
    ax[0].semilogy(dist,np.maximum(res[:,j],1e-4),['k','r'][j]+s,ms=4,label=l);ax[1].semilogy(dist,np.maximum(res[:,2+j],1e-4),['k','r'][j]+s,ms=4,label=l)
ax[0].set_ylabel('transfer entropy (bit)');ax[1].set_ylabel('PI (nat)')
for a in ax:a.set_xlabel('distance $d$ between nodes (sites)');a.set_xticks(dist)
ax[0].legend();fig.tight_layout();fs.save(fig,'ch23_note_pite',source_data=['simulation fig_nb4_pite.py'],params=dict(mu=mu,M=M,eps=eps,N=N,bins=nb,k=8))
