"""ch30 more3: compressed sensing of a Fourier-sparse spanwise streak signal from random point sensors (OMP)."""
from figstyle import *
from scipy.fft import dct
n=256;K=6;rng=np.random.default_rng(3)
Psi=dct(np.eye(n),norm='ortho',axis=0)       # columns = orthonormal cosine atoms
def omp(A,y,K):
    r=y.copy();S=[]
    for _ in range(K):
        S.append(int(np.argmax(np.abs(A.T@r))));c=np.linalg.lstsq(A[:,S],y,rcond=None)[0];r=y-A[:,S]@c
    z=np.zeros(A.shape[1]);z[S]=c;return z
ms=np.arange(8,81,4);T=200;ok=np.zeros(len(ms))
for i,m in enumerate(ms):
    for t in range(T):
        sup=rng.choice(np.arange(1,n),K,replace=False);c=np.zeros(n);c[sup]=rng.standard_normal(K)*np.sign(rng.standard_normal(K))+np.sign(rng.standard_normal(K))
        x=Psi@c;pts=rng.choice(n,m,replace=False);A=Psi[pts,:];z=omp(A,x[pts],K)
        ok[i]+=np.linalg.norm(Psi@z-x)/np.linalg.norm(x)<1e-6
ok/=T;print(dict(zip(ms,ok)),'K log(n/K)',K*np.log(n/K))
# one example
sup=np.sort(rng.choice(np.arange(1,40),K,replace=False));c=np.zeros(n);c[sup]=10*np.array([1,-.8,.6,.9,-.5,.7]);x=Psi@c
m=36;pts=np.sort(rng.choice(n,m,replace=False));z=omp(Psi[pts,:],x[pts],K);xr=Psi@z;print('example err',np.linalg.norm(xr-x)/np.linalg.norm(x),sup,np.nonzero(z)[0],abs(x).max())
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
ax[0].plot(ms,ok,'k-o',ms=3);ax[0].axvline(2*K*np.log(n/K),color='r',ls='--',label=r'$2K\ln(n/K)$');ax[0].set_xlabel('number of random point sensors $m$');ax[0].set_ylabel('probability of exact recovery');ax[0].legend(fontsize=8)
zz=np.arange(n)/n*10
ax[1].plot(zz,x,'k-',label='true profile');ax[1].plot(zz,xr,'r--',label='recovered, $m=36$');ax[1].plot(zz[pts],x[pts],'b.',ms=5,label='sensors')
ax[1].set_xlabel(r'$z/\lambda_s$ ($\lambda_s$ = reference wavelength)');ax[1].set_ylabel(r'$u'+"'"+r'/u_{\rm ref}$');ax[1].legend(fontsize=7,loc='upper right',ncol=1);ax[1].set_ylim(-2.8,4.2)
fig.tight_layout();save(fig,'ch30_more3_cs',params=dict(n=n,K=K,trials=T))
