from figstyle import *
def Pope(k,L,eta,C=1.5,p0=2,cL=6.78,beta=5.2,ce=0.4,eps=1):
    fL=(k*L/np.sqrt((k*L)**2+cL))**(5/3+p0); fe=np.exp(-beta*(((k*eta)**4+ce**4)**.25-ce)); return C*eps**(2/3)*k**(-5/3)*fL*fe
fig,ax=plt.subplots(1,2,figsize=(8.4,3.2))
a=ax[0]
nu=1e-4
for L,c,ls in [(1,'b','--'),(1,'r','-'),(1,'k','-.')]:
    pass
for Re,c,ls in [(1e3,'b','--'),(1e5,'r','-'),(1e7,'k','-.')]:
    L=1.0; u=1.0; eps=u**3/L; nu=u*L/Re; eta=(nu**3/eps)**.25; k=np.logspace(-1,np.log10(2*np.pi/eta*0.6),600)
    a.loglog(k*L,Pope(k,L,eta,eps=eps)/(u**2*L),c=c,ls=ls,label=r'$Re_L=10^{%d}$, $L/\eta=%.0f$'%(np.log10(Re),L/eta))
kk=np.logspace(0.5,3.3,10); a.loglog(kk,1.5*kk**(-5/3)*2,'k:',lw=.7); a.text(60,0.02,r'$k^{-5/3}$',fontsize=9)
a.set_xlabel(r'$kL$'); a.set_ylabel(r'$E(k)/(u^2L)$'); a.set_ylim(1e-13,10); a.set_xlim(0.3,3e4); a.legend(fontsize=8,loc='lower left')
b=ax[1]; rng=np.random.default_rng(3); N=2048; x=np.linspace(0,1,N,endpoint=False)
k=np.fft.rfftfreq(N,1/N)[1:]; amp=lambda p: k**(-p/2)
ph=np.exp(2j*np.pi*rng.random(len(k))); f2=np.zeros(N//2+1,complex); f2[1:]=amp(5/3)*ph; s2=np.fft.irfft(f2,N); s2/=s2.std()
g=np.exp(-((x-0.5)/0.05)**2); g/=g.std()
b.plot(x,g+4,'k-'); b.plot(x,s2,'r-',lw=.8); b.set_xlabel(r'$x/L$'); b.set_yticks([]); b.set_ylim(-4,9)
b.text(0.02,8.0,r'single-scale pulse: $|\hat g(k)|$ smooth, phase-locked',fontsize=8); b.text(0.02,-3.6,r'synthetic $k^{-5/3}$ random-phase signal',fontsize=8,color='r')
fig.tight_layout(); save(fig,'ch12_scales_spectrum',params=dict(model='Pope model spectrum',note='model curves; synthetic signal seed 3'))
# Fourier spectra of the two signals
fig,ax=plt.subplots(figsize=(5.2,3.2))
kg=np.arange(1,400); ax.loglog(kg,np.abs(np.fft.rfft(g))[1:400]/N,'k-',label='single-scale Gaussian pulse'); ax.loglog(kg,np.abs(np.fft.rfft(s2))[1:400]/N,'r-',lw=.8,label=r'synthetic $k^{-5/3}$ signal')
ax.set_xlabel(r'wavenumber index $k$'); ax.set_ylabel(r'$|\hat u_k|/N$'); ax.set_ylim(1e-8,1); ax.legend(fontsize=8,loc='lower left')
fig.tight_layout(); save(fig,'ch12_fourier_modes',params=dict(seed=3))
