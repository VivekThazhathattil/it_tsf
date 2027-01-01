from figstyle import *
D=1.0
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9))
x=np.linspace(-4,4,801)
for D_,ls,c in [(0.5,'-','r'),(1.5,'--','b')]:
    s=D_/np.sqrt(12);ax[0].plot(x,np.exp(-x**2/(2*s*s))/np.sqrt(2*np.pi*s*s),ls=ls,color=c,label=r'$\Delta=%.1f$'%D_)
ax[0].set_xlabel(r'$x$');ax[0].set_ylabel(r'$G(x)$');ax[0].legend(title='Gaussian',title_fontsize=8);ax[0].set_xlim(-2,2)
k=np.linspace(0,3*np.pi,900)
ax[1].plot(k,np.exp(-k**2/24),'r-',label='Gaussian')
ax[1].plot(k,np.sinc(k/(2*np.pi)),'b--',label='box (top-hat)')
ax[1].plot(k,(k<=np.pi)*1.0,'k-.',label='sharp spectral')
ax[1].plot(k,np.cos(k),'m:',label='two-point average')
ax[1].axhline(0,color='gray',lw=0.5);ax[1].set_xlabel(r'$k\Delta$');ax[1].set_ylabel(r'$\hat G(k)$');ax[1].set_xlim(0,3*np.pi)
ax[1].set_xticks([0,np.pi,2*np.pi,3*np.pi]);ax[1].set_xticklabels(['0',r'$\pi$',r'$2\pi$',r'$3\pi$']);ax[1].legend(fontsize=7.5,loc='upper right')
ax[1].set_ylim(-1.1,1.1)
fig.tight_layout();save(fig,'ch14_filters',params=dict(widths=[0.5,1.5]))
# filtered multiscale signal
rng=np.random.default_rng(7);N=4096;L=2*np.pi;xx=L*np.arange(N)/N;K=np.fft.rfftfreq(N,1/N)
a=np.zeros(len(K),complex);a[1:300]=K[1:300]**(-5/6-0.0)*np.exp(2j*np.pi*rng.random(299))*np.exp(-(K[1:300]/150)**2)
u=np.fft.irfft(a,N);u/=u.std()
fig,ax=plt.subplots(1,2,figsize=(6.6,2.9),gridspec_kw=dict(width_ratios=[1.4,1]))
ax[0].plot(xx,u,color='0.6',lw=0.7,label=r'$u$')
for D_,ls,c in [(0.3,'-','r'),(1.0,'--','b')]:
    ub=np.fft.irfft(np.fft.fft(u)[:len(K)]*np.exp(-K**2*D_**2/24),N)
    ax[0].plot(xx,ub,ls=ls,color=c,label=r'$\bar u,\ \Delta=%.1f$'%D_)
    Eb=np.abs(np.fft.rfft(ub))**2;
ax[0].set_xlabel(r'$x$');ax[0].set_ylabel(r'$u/u_{\rm rms}$');ax[0].set_xlim(0,L);ax[0].legend(ncol=3,fontsize=7.5,loc='upper center',bbox_to_anchor=(0.5,1.17))
E=np.abs(np.fft.rfft(u))**2
ax[1].loglog(K[1:300],E[1:300],color='0.6',label=r'$u$')
for D_,ls,c in [(0.3,'-','r'),(1.0,'--','b')]:
    ax[1].loglog(K[1:300],(E*np.exp(-K**2*D_**2/12))[1:300],ls=ls,color=c,label=r'$\Delta=%.1f$'%D_)
ax[1].set_xlabel(r'$k$');ax[1].set_ylabel(r'$E(k)$ (arb.)');ax[1].set_ylim(1e-1,1e7);ax[1].legend(fontsize=7.5,loc='lower left')
fig.tight_layout();save(fig,'ch14_filtered_signal',params=dict(seed=7,widths=[0.3,1.0]))
