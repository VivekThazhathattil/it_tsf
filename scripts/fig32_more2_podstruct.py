"""ch32 more2: POD of a localized structure at random streamwise position vs fixed position."""
from figstyle import *
rng=np.random.default_rng(1); N=256; x=np.linspace(0,2*np.pi,N,endpoint=False); ns=1000; s=0.35
def bump(x0): d=(x-x0+np.pi)%(2*np.pi)-np.pi; return np.exp(-d**2/(2*s**2))*(1-d**2/s**2*0.0)
XR=np.array([bump(rng.uniform(0,2*np.pi)) for _ in range(ns)]).T
XF=np.array([a*bump(np.pi) for a in rng.standard_normal(ns)]).T
def pod(X): U,sv,_=np.linalg.svd(X,full_matrices=False); return U,sv**2/X.shape[1]
UR,lR=pod(XR);UF,lF=pod(XF)
fig,ax=plt.subplots(1,3,figsize=(7.4,2.7))
ax[0].semilogy(np.arange(1,31),lR[:30]/lR.sum(),'ko',label='random position');ax[0].semilogy(np.arange(1,31),lF[:30]/lF.sum()+1e-17,'rs',mfc='none',label='fixed position')
ax[0].set_xlabel('mode number');ax[0].set_ylabel('energy fraction');ax[0].set_ylim(1e-8,2);ax[0].legend(fontsize=7)
for i,(c,ls) in enumerate(zip('krb',['-','--','-.'])): ax[1].plot(x,UR[:,i]*np.sqrt(N),c+ls,label='mode %d'%(i+1))
ax[1].set_xlabel('$x$');ax[1].set_ylabel('POD mode (normalised)');ax[1].legend(fontsize=7)
ax[2].plot(x,UF[:,0]*np.sqrt(N)*np.sign(UF[:,0].max()),'r-',label='POD mode 1 (fixed)');ax[2].plot(x,bump(np.pi)/np.sqrt((bump(np.pi)**2).mean()),'k:',label='structure');ax[2].set_xlabel('$x$');ax[2].set_ylabel('amplitude (normalised)');ax[2].legend(fontsize=7)
fig.tight_layout();save(fig,'ch32_more2_podstruct',params=dict(N=N,ns=ns,width=s))
cs=np.cumsum(lR)/lR.sum();print('modes for 90/99%',np.argmax(cs>0.9)+1,np.argmax(cs>0.99)+1,'eig1,2,3',lR[:3]/lR.sum(),'fixed first frac',lF[0]/lF.sum())
# analytic: lambda_k ∝ |hat b(k)|^2 ; hat b(k)=sqrt(2pi) s exp(-k^2 s^2/2)
k=np.arange(0,6);print('pred ratio e^{-k^2 s^2}',np.exp(-k**2*s**2))
print('measured modes pair 2,3:',lR[1],lR[2],'4,5',lR[3],lR[4], 'ratio (k=1 vs k=2)',lR[1]/lR[3], 'pred',np.exp(-s**2*(1-4)))
