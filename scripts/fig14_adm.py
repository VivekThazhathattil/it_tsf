from figstyle import *
k=np.linspace(0,12,1200)   # k*Delta
G=np.exp(-k**2/24)
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
sty=[('k','-'),('r','--'),('b','-.'),('c',':'),('m',(0,(5,1,1,1,1,1)))]
ax[0].plot(k,G,color='0.55',lw=2.2,label=r'$\hat G$')
for n,(c,ls) in zip([0,1,2,4,8],[(('k','-')),('r','--'),('b','-.'),('c',':'),('m',(0,(5,1,1,1,1,1)))] ) if False else zip([1,2,4,8],sty[1:]):
    ax[0].plot(k,1-(1-G)**(n+1),color=c,ls=ls,label=r'$N=%d$'%n)
ax[0].axhline(1,color='gray',lw=0.5);ax[0].set_xlabel(r'$k\Delta$');ax[0].set_ylabel(r'$\hat Q_N\hat G$');ax[0].legend(fontsize=8,loc='lower left');ax[0].set_xlim(0,12);ax[0].set_ylim(0,1.1)
for n,(c,ls) in zip([1,2,4,8],sty[1:]):
    ax[1].semilogy(k,(1-(1-G)**(n+1))/G,color=c,ls=ls,label=r'$N=%d$'%n)
ax[1].semilogy(k,1/G,color='0.55',lw=2.2,label=r'$\hat G^{-1}$')
ax[1].set_xlabel(r'$k\Delta$');ax[1].set_ylabel(r'$\hat Q_N(k)$');ax[1].set_xlim(0,12);ax[1].set_ylim(1,1e4);ax[1].legend(fontsize=8,loc='upper left')
fig.tight_layout();save(fig,'ch14_adm_transfer',params=dict(filter='Gaussian, Ghat=exp(-(k Delta)^2/24)',N=[1,2,4,8]))
# deconvolution of a filtered, slightly noisy signal
rng=np.random.default_rng(1);n=512;xx=2*np.pi*np.arange(n)/n;K=np.fft.rfftfreq(n,1/n)
u=np.tanh((xx-np.pi)/0.08)+0.3*np.sin(3*xx)+0.15*np.sin(11*xx)
D=0.5;Gh=np.exp(-K**2*D**2/24)
ub=np.fft.irfft(np.fft.rfft(u)*Gh,n)
noise=2e-2*rng.standard_normal(n)
ubn=ub+noise
def dec(f,N):
    Q=sum((1-Gh)**m for m in range(N+1));return np.fft.irfft(np.fft.rfft(f)*Q,n)
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9),sharey=True)
for a,(f,ttl) in zip(ax,[(ub,'noise-free'),(ubn,r'noise amplitude $2\times10^{-2}$')]):
    a.plot(xx,u,'k-',lw=1.0,label=r'$u$');a.plot(xx,ub,color='0.6',lw=2.0,label=r'$\bar u$')
    a.plot(xx,dec(f,2),'r--',label=r'$N=2$');a.plot(xx,dec(f,10),'b-.',label=r'$N=10$')
    a.set_xlim(2.0,4.3);a.set_xlabel(r'$x$');a.text(0.04,0.06,ttl,transform=a.transAxes,fontsize=8)
ax[0].set_ylabel(r'$u$');ax[0].set_ylim(-1.7,1.9);ax[0].legend(fontsize=7.5,ncol=2,loc='upper left')
fig.tight_layout();save(fig,'ch14_adm_deconv',params=dict(Delta=D,noise=2e-2,seed=1,N=[2,10]))
print('rms err',[np.sqrt(np.mean((dec(f,N)-u)**2)) for f in (ub,ubn) for N in (0,2,10)])
