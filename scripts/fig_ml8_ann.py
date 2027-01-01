import numpy as np, matplotlib.pyplot as plt, figstyle as fs, warnings, os
os.environ['LOKY_MAX_CPU_COUNT']='4'; warnings.filterwarnings('ignore')
from sklearn.cluster import KMeans
rng=np.random.default_rng(0); n,d,nc=20000,64,50; cent=rng.normal(size=(nc,d)); X=cent[rng.integers(nc,size=n)]+.6*rng.normal(size=(n,d)); X/=np.linalg.norm(X,axis=1,keepdims=True)
Q=X[rng.choice(n,200,replace=False)]+.05*rng.normal(size=(200,d)); Q/=np.linalg.norm(Q,axis=1,keepdims=True); gt=np.argsort(-(Q@X.T),1)[:,:10]
fig,ax=plt.subplots(1,2,figsize=(6.8,2.9))
for nl,sty in ((20,'b-.'),(100,'k-'),(400,'r--')):
    km=KMeans(nl,n_init=1,random_state=0).fit(X); lab=km.labels_; C=km.cluster_centers_; R=[];Cs=[]
    for npb in (1,2,3,5,8,12,20):
        if npb>nl: continue
        rec=[];cost=[]
        for qi,q in enumerate(Q):
            cs=np.argsort(-(C@q))[:npb]; idx=np.concatenate([np.where(lab==c)[0] for c in cs]); cost.append(len(idx)+nl); top=idx[np.argsort(-(X[idx]@q))[:10]]; rec.append(len(set(top)&set(gt[qi]))/10)
        R.append(np.mean(rec)); Cs.append(np.mean(cost)/n)
    ax[0].semilogx(Cs,R,sty,marker='o',ms=3,label=r'$n_{\rm list}=%d$'%nl)
ax[0].set_xlabel('fraction of the $n$ vectors compared'); ax[0].set_ylabel('recall@10'); ax[0].legend(loc='lower right')
for dim,sty in ((2,'k-'),(10,'r--'),(100,'b-.'),(1000,'c:')):
    Z=rng.normal(size=(2000,dim)); q=rng.normal(size=dim); D=np.linalg.norm(Z-q,axis=1); D/=D.mean(); h,e=np.histogram(D,bins=60,range=(0,2.2),density=True); ax[1].plot(.5*(e[1:]+e[:-1]),h,sty,label='$d=%d$'%dim)
ax[1].set_xlabel('distance / mean distance'); ax[1].set_ylabel('density'); ax[1].legend(loc='upper left')
fig.tight_layout(); fs.save(fig,'ch34_ml_ann',params=dict(n=n,d=d,clusters=nc,seed=0))
