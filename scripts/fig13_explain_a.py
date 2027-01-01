from figstyle import *
# (1) triad: product of two modes; (2) Gibbs overshoot; (3) aliasing on N=8 points
x=np.linspace(0,2*np.pi,2001)
fig,ax=plt.subplots(1,2,figsize=(6.8,2.7))
ax[0].plot(x,np.sin(3*x),'k-',lw=0.9,label=r'$\sin3x$');ax[0].plot(x,np.sin(4*x),'r--',lw=0.9,label=r'$\sin4x$');ax[0].plot(x,np.sin(3*x)*np.sin(4*x),'b-.',lw=1.4,label=r'product')
ax[0].set_xlabel(r'$x$');ax[0].set_ylabel('amplitude');ax[0].set_xlim(0,2*np.pi);ax[0].set_ylim(-1.3,1.9);ax[0].legend(ncol=3,loc='upper center',fontsize=7)
ax[0].set_xticks([0,np.pi,2*np.pi]);ax[0].set_xticklabels(['0.00','3.14','6.28'])
n=np.arange(1,10);f=np.sin(3*x)*np.sin(4*x);fc=np.array([2/np.pi/2*np.trapezoid(f*np.cos(m*x),x)/1 for m in n])
amp=np.array([abs(np.trapezoid(f*np.cos(m*x),x))/np.pi for m in n])
ax[1].stem(n[amp>1e-6]-0.12,amp[amp>1e-6],linefmt='b-',markerfmt='bo',basefmt='k-',label='product')
ax[1].stem([3.12,4.12],[1,1],linefmt='k--',markerfmt='ks',basefmt=' ',label='inputs')
ax[1].set_xlabel('wavenumber');ax[1].set_ylabel('Fourier amplitude');ax[1].set_xlim(0,9);ax[1].set_ylim(0,1.3);ax[1].legend(fontsize=7)
print('product cos amplitudes',dict(zip(n,amp.round(3))))
fig.tight_layout();save(fig,'ch13_triad_modes',params=dict(k1=3,k2=4))
# Gibbs
M=lambda N,t:sum(4/np.pi/m*np.sin(m*t) for m in range(1,N+1,2))
t=np.linspace(-0.6,3.14159,3000);fig,ax=plt.subplots(1,2,figsize=(6.8,2.7))
for i,N in enumerate([5,21,101]):
    s=M(N,t);ax[0].plot(t,s,color=list(C.values())[i],ls=LS[i],lw=1,label=r'$N=%d$'%N)
    print('N',N,'max',s.max(),'overshoot frac of jump',(s.max()-1)/2)
ax[0].axhline(1.0,color='gray',lw=0.5);ax[0].axhline(1.179,color='gray',lw=0.5,ls=':');ax[0].set_xlabel(r'$x$');ax[0].set_ylabel('partial sum');ax[0].set_xlim(-0.6,3.1);ax[0].legend(fontsize=7,loc='lower right')
tz=np.linspace(0,0.5,2000)
for i,N in enumerate([5,21,101]):
    ax[1].plot(tz,M(N,tz),color=list(C.values())[i],ls=LS[i],lw=1)
ax[1].axhline(1.0,color='gray',lw=0.5);ax[1].axhline(1.179,color='gray',lw=0.5,ls=':');ax[1].set_xlabel(r'$x$ (zoom near the jump)');ax[1].set_ylabel('partial sum');ax[1].set_xlim(0,0.5)
fig.tight_layout();save(fig,'ch13_gibbs',params=dict(N=[5,21,101]))
# aliasing
N=8;xs=2*np.pi*np.arange(N)/N;fig,ax=plt.subplots(figsize=(5.2,2.5))
ax.plot(x,np.cos(6*x),'k-',lw=0.9,label=r'$\cos6x$ (true product mode)');ax.plot(x,np.cos(2*x),'r--',lw=0.9,label=r'$\cos2x$ (what the grid sees)');ax.plot(xs,np.cos(6*xs),'bo',ms=5,label=r'$N=8$ grid points')
print('alias check',np.allclose(np.cos(6*xs),np.cos(2*xs)))
ax.set_xlabel(r'$x$');ax.set_ylabel('amplitude');ax.set_xlim(0,2*np.pi);ax.set_ylim(-1.2,2.0);ax.legend(ncol=2,fontsize=7,loc='upper center');ax.set_xticks([0,np.pi,2*np.pi]);ax.set_xticklabels(['0.00','3.14','6.28'])
fig.tight_layout();save(fig,'ch13_aliasing',params=dict(N=8))
