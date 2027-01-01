import numpy as np, figstyle as fs, matplotlib.pyplot as plt
rng=np.random.default_rng(0); n,p,sig,reps=40,200,0.5,300
sc=1/np.arange(1,201)**0.75; sc=sc/np.sqrt((sc**2).sum())
Ds=np.unique(np.r_[np.arange(2,40,2),np.arange(36,45),np.arange(46,201,6),np.arange(58,201,6),200])
def run(lam):
    te=[];tr=[]
    for D in Ds:
        a=[];b=[]
        for _ in range(reps//3):
            X=rng.normal(size=(n,p)); bt=rng.normal(size=p)*sc; y=X@bt+sig*rng.normal(size=n)
            Xd=X[:,:D]
            if lam==0: w=np.linalg.pinv(Xd)@y
            else: w=np.linalg.solve(Xd.T@Xd+lam*np.eye(D),Xd.T@y)
            a.append(np.sum((w-bt[:D])**2)+np.sum(bt[D:]**2)+sig**2); b.append(np.mean((Xd@w-y)**2))
        te.append(np.median(a)); tr.append(np.median(b))
    return np.array(te),np.array(tr)
te0,tr0=run(0); te1,_=run(0.5)
fig,ax=plt.subplots(1,2,figsize=(9,3.3))
ax[0].semilogy(Ds,te0,'k-',label='test, min-norm (ridgeless)');ax[0].semilogy(Ds,tr0+1e-3,'r--',label='training');ax[0].semilogy(Ds,te1,'b-.',label=r'test, ridge $\lambda=0.5$')
ax[0].axvline(n,color='c',ls=':');ax[0].axhline(sig**2,color='g',ls=':');ax[0].set_xlabel('number of features $D$ used');ax[0].set_ylabel("median squared error");ax[0].legend()
ax[1].plot(Ds[Ds<=60],te0[Ds<=60],'k-o',ms=3);ax[1].axvline(n,color='c',ls=':');ax[1].set_xlabel('$D$ (zoom)');ax[1].set_ylabel('test error')
fs.save(fig,'ch33_ml_dd',params=dict(n=n,p=p,sig=sig))
for D in [2,6,10,14,20,30,36,38,40,42,44,58,100,200]:
    i=list(Ds).index(D); print(D,round(te0[i],3),round(tr0[i],3),round(te1[i],3))
print('min test',Ds[te0.argmin()],te0.min(),'noise',sig**2)
