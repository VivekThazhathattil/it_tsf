import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
rng=np.random.default_rng(5);w=np.array([.9,.1]);m=np.array([-4,4.])
def score(x,sig):
    v=1+sig**2;lw=np.log(w)[None,:]-0.5*(x[:,None]-m[None,:])**2/v;r=np.exp(lw-lw.max(1,keepdims=True));r/=r.sum(1,keepdims=True);return (r*(m[None,:]-x[:,None])).sum(1)/v
def run(sigmas,steps,eps0=0.05,N=20000):
    x=rng.normal(size=N)*8
    for sg in sigmas:
        eps=eps0*(1+sg**2)/(1+sigmas[-1]**2) if len(sigmas)>1 else eps0
        for _ in range(steps): x=x+eps*score(x,sg)+np.sqrt(2*eps)*rng.normal(size=N)
    return x
xa=run([0.],2000);xb=run(list(np.geomspace(10,1e-3,12)),200)
g=np.linspace(-9,9,400);p=sum(wi*np.exp(-(g-mi)**2/2)/np.sqrt(2*np.pi) for wi,mi in zip(w,m))
fig,ax=plt.subplots();bins=np.linspace(-9,9,60)
ax.hist(xa,bins,density=True,histtype='step',color='r',ls='--',label='plain Langevin');ax.hist(xb,bins,density=True,histtype='step',color='b',ls='-.',label='annealed Langevin');ax.plot(g,p,'k-',label='target')
ax.set_xlabel('$x$');ax.set_ylabel('density');ax.legend()
fs.save(fig,'ch34_ml_langevin',params=dict(weights=[.9,.1],means=[-4,4],plain_right_frac=float(np.mean(xa>0)),annealed_right_frac=float(np.mean(xb>0))))
print(np.mean(xa>0),np.mean(xb>0))
