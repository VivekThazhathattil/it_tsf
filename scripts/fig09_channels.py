from figstyle import *
S=lambda fig,*a,**k:(fig.tight_layout(),save(fig,*a,**k))
from scipy import integrate
hb=lambda p: np.where((p<=0)|(p>=1),0,-p*np.log2(np.clip(p,1e-300,1))-(1-p)*np.log2(np.clip(1-p,1e-300,1)))
# --- Z-channel: C(eps)/eps in nats -> 1/e
fig,ax=plt.subplots(figsize=(5.2,3.2))
e=np.logspace(-4,np.log10(0.99),300); Cn=np.log(1+e*(1-e)**((1-e)/e))
ax.semilogx(e,Cn/e,'r-',label=r'$C(\epsilon)/\epsilon$ (exact)')
ee=np.array([1e-3,1e-2,1e-1,.5]); q=np.linspace(0,1,20001); h=lambda x:-x*np.log(x+1e-300)-(1-x)*np.log(1-x+1e-300)
ax.semilogx(ee,[ (h(q*x)-q*h(x)).max()/x for x in ee],'ko',label='numerical maximisation')
ax.axhline(1/np.e,color='b',ls='--',label=r'$\mathrm{e}^{-1}=0.368$')
ax.set_xlabel(r'$\epsilon=W(1|1)$');ax.set_ylabel(r'$C(\epsilon)/\epsilon$ (nats)');ax.set_xlim(1e-4,1);ax.set_ylim(0.30,0.60);ax.legend()
S(fig,'ch09_zchannel',params=dict(formula='ln(1+e(1-e)^((1-e)/e))'))
# --- Eb/N0 vs spectral efficiency, C vs W
fig,(a1,a2)=plt.subplots(1,2,figsize=(6.6,3.0))
eta=np.logspace(-2,1.2,300); EbN0=(2**eta-1)/eta
a1.semilogx(eta,10*np.log10(EbN0),'r-',label='Shannon limit')
a1.axhline(10*np.log10(np.log(2)),color='b',ls='--',label=r'$-1.59$ dB')
a1.fill_between(eta,10*np.log10(EbN0),20,color='0.9');a1.text(0.05,12,'reliable',fontsize=9)
a1.set_xlabel(r'$\eta=R/W$ (bit/s/Hz)');a1.set_ylabel(r'$E_b/N_0$ (dB)');a1.set_xlim(1e-2,16);a1.set_ylim(-2,20);a1.legend(loc='lower right')
x=np.logspace(-2,2,300) # x=W N0/P
a2.semilogx(x,x*np.log2(1+1/x)/(1/np.log(2)),'r-')   # C/(P/(N0 ln2)) 
a2.axhline(1,color='b',ls='--')
a2.set_xlabel(r'$W N_0/\bar P$');a2.set_ylabel(r'$C\,N_0\ln 2/\bar P$');a2.set_xlim(1e-2,100);a2.set_ylim(0,1.05)
S(fig,'ch09_ebno',params=dict(note='C=W log2(1+P/(N0 W))'))
# --- capacity vs rho for two-look channel
fig,ax=plt.subplots(figsize=(5.2,3.2))
rho=np.linspace(-0.98,1,400)
for s,ls_,c in zip([1,3,10],LS,'rbk'): ax.plot(rho,.5*np.log2(1+2*s/(1+rho)),c,ls=ls_,label=r'$P/N=%g$'%s)
ax.set_xlabel(r'noise correlation $\rho$');ax.set_ylabel('$C$ (bit per use)');ax.set_xlim(-1,1);ax.set_ylim(0,5);ax.legend()
S(fig,'ch09_looks')
# --- exponential-noise channel: Monte Carlo of the optimal input
rng=np.random.default_rng(1); mu,lam,n=1.0,3.0,400000
X=np.where(rng.random(n)<mu/(lam+mu),0,rng.exponential(lam+mu,n)); Y=X+rng.exponential(mu,n)
fig,(a1,a2)=plt.subplots(1,2,figsize=(6.6,2.9))
yy=np.linspace(0,20,400);a1.hist(Y,bins=100,range=(0,20),density=True,color='0.8',label='simulation of $X+Z$')
a1.plot(yy,np.exp(-yy/(lam+mu))/(lam+mu),'r-',label=r'$\mathrm{Exp}(\lambda+\mu)$ density');a1.set_xlabel('$y$');a1.set_ylabel('density');a1.set_xlim(0,20);a1.legend()
s=np.logspace(-2,2,200);a2.semilogx(s,np.log2(1+s),'r-');a2.set_xlabel(r'$\lambda/\mu$');a2.set_ylabel(r'$C$ (bit per use)');a2.set_xlim(1e-2,100);a2.set_ylim(0,7)
S(fig,'ch09_expnoise',params=dict(mu=mu,lam=lam,n=n,seed=1,meanX=float(X.mean()),meanY=float(Y.mean())))
# --- fading: I(X;Y|V) vs I(X;Y), on-off fading, Gaussian input
def Ixy(P,N=1.0):
    y=np.linspace(-60,60,24001);dy=y[1]-y[0]
    g=lambda y,v:np.exp(-y**2/(2*v))/np.sqrt(2*np.pi*v)
    fy=.5*g(y,N)+.5*g(y,N+P); hY=-np.sum(fy*np.log2(fy+1e-300))*dy
    xs,w=np.polynomial.hermite_e.hermegauss(60);w=w/w.sum();hYX=0
    for xi,wi in zip(xs*np.sqrt(P),w):
        f=.5*g(y,N)+.5*g(y-xi,N);hYX+=wi*(-np.sum(f*np.log2(f+1e-300))*dy)
    return hY-hYX
snr=10**(np.linspace(-10,25,18)/10)
I1=np.array([Ixy(P) for P in snr]);I2=.25*np.log2(1+snr)
fig,ax=plt.subplots(figsize=(5.2,3.2));d=10*np.log10(snr)
ax.plot(d,I2,'r-',label=r'$I(X;Y|V)$ (receiver knows $V$)');ax.plot(d,I1,'k--o',ms=3,label=r'$I(X;Y)$ ($V$ unknown)')
ax.set_xlabel(r'$P/N$ (dB)');ax.set_ylabel('bit per use');ax.set_xlim(-10,25);ax.set_ylim(0,2.2);ax.legend()
S(fig,'ch09_fading',params=dict(V='Bernoulli(1/2) on-off',X='Gaussian'))
# --- discrete input uniform noise
fig,(a1,a2)=plt.subplots(1,2,figsize=(6.6,2.9));a=2.0;p=.5
y=np.linspace(-.2,a+1.2,1000)
f0=(1-p)/a*((y>=0)&(y<=a));f1=p/a*((y>=1)&(y<=a+1))
a1.plot(y,f0,'b--',label=r'$(1-p)f_{Z}(y)$, $X=0$');a1.plot(y,f1,'c-.',label=r'$p f_Z(y-1)$, $X=1$');a1.plot(y,f0+f1,'r-',label=r'$f_Y(y)$')
a1.axvspan(1,a,color='0.9');a1.set_xlabel('$y$');a1.set_ylabel('density');a1.set_xlim(-.2,a+1.2);a1.set_ylim(0,.6);a1.legend(loc='upper left',fontsize=8)
a1.text((1+a)/2,.02,'overlap',ha='center',fontsize=8)
pp=np.linspace(0,1,300)
for av,c,l in zip([1.5,2,4],'rbk',LS): a2.plot(pp,hb(pp)/av,c,ls=l,label=r'$a=%g$'%av)
a2.set_xlabel(r'$p=\Pr\{X=1\}$');a2.set_ylabel(r'$I(X;Y)=h_b(p)/a$ (bit)');a2.set_xlim(0,1);a2.set_ylim(0,1);a2.legend()
S(fig,'ch09_unifnoise')
