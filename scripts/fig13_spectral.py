from figstyle import *
from scipy.special import erfc
cols=list(C.values())
# (a) Fourier coefficients of periodic functions of different smoothness; (b) differentiation error spectral vs 2nd-order FD
N=4096;x=2*np.pi*np.arange(N)/N;n=np.arange(1,200)
fs={r'analytic $1/(1.5-\cos x)$':1/(1.5-np.cos(x)),r'kink $|\sin x|$ ($C^0$)':np.abs(np.sin(x)),r'jump (square wave)':np.sign(np.sin(x))}
fig,ax=plt.subplots(1,2,figsize=(6.8,2.9))
for i,(lab,f) in enumerate(fs.items()):
    c=np.abs(np.fft.rfft(f)/N)[1:200]
    if 'jump' in lab: c=c[::2]; nn=n[::2]
    elif 'kink' in lab: c=c[1::2]; nn=n[1::2]
    else: nn=n
    ax[0].loglog(nn,c+1e-18,color=cols[i],ls=LS[i],label=lab)
ax[0].set_ylim(1e-12,1);ax[0].set_xlim(1,200);ax[0].set_xlabel(r'wavenumber index $n$');ax[0].set_ylabel(r'$|\hat f_n|$');ax[0].legend(fontsize=7,loc='lower left')
Ns=np.array([8,12,16,24,32,48,64,96,128]);es=[];ef=[]
for M in Ns:
    xx=2*np.pi*np.arange(M)/M;u=np.exp(np.sin(xx));ex=np.cos(xx)*u
    k=np.fft.fftfreq(M,1/M);k[M//2]=0;es.append(abs(np.fft.ifft(1j*k*np.fft.fft(u)).real-ex).max())
    h=2*np.pi/M;ef.append(abs((np.roll(u,-1)-np.roll(u,1))/(2*h)-ex).max())
ax[1].loglog(Ns,es,'r-o',ms=3,label='Fourier spectral');ax[1].loglog(Ns,ef,'k--s',ms=3,label='2nd-order central');ax[1].loglog(Ns,0.3*(Ns/8.)**-2.,'b:',lw=1,label=r'$N^{-2}$')
ax[1].set_xlabel(r'number of grid points $N$');ax[1].set_ylabel(r'max error of $u_x$');ax[1].set_ylim(1e-14,1);ax[1].legend(fontsize=7,loc='lower left')
fig.tight_layout();save(fig,'ch13_spectral_decay',params=dict(N=N))
# heat equation from a step
nu=1.0;xx=np.linspace(-6,6,1201);kap=np.linspace(0.01,12,600)
fig,ax=plt.subplots(1,2,figsize=(6.8,2.9))
for i,t in enumerate([0,0.05,0.2,1.0]):
    if t==0: u=(xx>=0)*1.0;uh=1/kap
    else: u=0.5*erfc(-xx/(2*np.sqrt(nu*t)));uh=np.exp(-nu*kap**2*t)/kap
    ax[0].plot(xx,u,color=cols[i],ls=LS[i],label=r'$\nu t=%.2f$'%(nu*t));ax[1].loglog(kap,uh,color=cols[i],ls=LS[i])
ax[0].set_xlabel(r'$x$');ax[0].set_ylabel(r'$u/A$');ax[0].set_xlim(-6,6);ax[0].set_ylim(-0.05,1.05);ax[0].legend(fontsize=8,loc='upper left')
ax[1].set_xlabel(r'$\kappa$');ax[1].set_ylabel(r'$|\hat u(\kappa,t)|/A$');ax[1].set_xlim(0.01,12);ax[1].set_ylim(1e-8,100)
fig.tight_layout();save(fig,'ch13_heat_step',params=dict(nu=nu,times=[0,0.05,0.2,1.0]))
