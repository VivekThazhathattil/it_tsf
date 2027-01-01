import numpy as np
import figstyle as fs, matplotlib.pyplot as plt
rng=np.random.default_rng(1); sig=3.0
I=lambda r:0.5*np.log2(1+r**2)          # r = sigma/eps
Hq=lambda r:np.log2(r)+0.5*np.log2(2*np.pi*np.e/12)
def mi_mc(eps,N=3_000_000):
    d=rng.normal(0,sig,N);m=d+rng.normal(0,eps,N);w=eps/3;ed=np.arange(-5*sig,5*sig+w,w);eb=np.arange(-5*sig-4*eps,5*sig+4*eps+w,w)
    J,_,_=np.histogram2d(d,m,bins=[ed,eb]);J/=J.sum();px=J.sum(1,keepdims=True);py=J.sum(0,keepdims=True);nz=J>0
    return (J[nz]*np.log2(J[nz]/(px@py)[nz])).sum()
print('eps=0.1',I(30),Hq(30)); 
ep=[0.3,0.6,1.0,2.0];mc=[mi_mc(e) for e in ep];print([ (e,round(m,3),round(I(sig/e),3)) for e,m in zip(ep,mc)])
print('field',4096*2*I(30),'bits', 4096*2*I(30)/8,'bytes; raw',1024*1024*2*12,'ratio',1024*1024*2*12/(4096*2*I(30)))
r=np.logspace(-0.3,2.5,200)
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
ax[0].semilogx(r,I(r),'k-',label=r'$\frac{1}{2}\log_2(1+\sigma^2/\epsilon^2)$');ax[0].semilogx(r[r>3],Hq(r[r>3]),'r--',label=r'$\log_2(\sigma/\epsilon)+0.25$')
ax[0].semilogx(sig/np.array(ep),mc,'bo',ms=4,label='Monte Carlo');ax[0].semilogx([30],[I(30)],'ks',mfc='none');ax[0].set_xlabel(r'signal-to-error ratio $\sigma/\epsilon$');ax[0].set_ylabel('bits per component');ax[0].legend()
g=np.array([16,32,64,128,256]);ax[1].loglog(g**2,g**2*2*I(30),'k-o',ms=3,label=r'velocity field, $\sigma/\epsilon=30$');ax[1].loglog(g**2,g**2*2*I(10),'r--s',ms=3,label=r'$\sigma/\epsilon=10$');ax[1].axhline(1024*1024*2*12,color='b',ls='-.',label='raw image pair, 12 bit')
ax[1].set_xlabel('number of vectors $N_v$');ax[1].set_ylabel('bits per snapshot');ax[1].legend(loc='upper left',fontsize=8)
fig.tight_layout();fs.save(fig,'ch01_more3_piv',params=dict(sigma=sig))
