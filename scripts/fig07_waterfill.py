from figstyle import *
from scipy.optimize import brentq
def wf(s2,P):
    nu=brentq(lambda m:np.maximum(m-s2,0).sum()-P,s2.min(),s2.max()+P); return nu,np.maximum(nu-s2,0)
s2=np.array([0.6,1.0,0.4,2.2,3.5,1.6]);P=4.0;nu,p=wf(s2,P)
fig,ax=plt.subplots(figsize=(5.2,3.0))
j=np.arange(1,7)
ax.bar(j,s2,color='0.75',ec='k',lw=.6,label=r'noise $\sigma_j^2$')
ax.bar(j,p,bottom=s2,color='c',ec='k',lw=.6,hatch='//',label=r'power $P_j^*$')
ax.axhline(nu,color='r',ls='--');ax.text(4.55,nu-0.05,r'water level $\nu$',color='r',ha='center',va='top',fontsize=8)
ax.set_xlim(0.4,6.6);ax.set_ylim(0,4.5);ax.set_xticks(j);ax.set_yticks([0,1,2,3,4])
ax.set_xlabel('sub-channel $j$');ax.set_ylabel('noise level / power');ax.legend(loc='upper left',ncol=2)
save(fig,'ch07_waterfill_bars',params=dict(s2=s2.tolist(),P=P,nu=nu))
C=0.5*np.log2(1+p/s2).sum();print('nu',nu,'p',p,'C',C,'equal-power C',0.5*np.log2(1+P/6/s2).sum())
# colored-noise water-filling
f=np.linspace(-.5,.5,2001);a=0.7
SZ=1/np.abs(1-a*np.exp(-2j*np.pi*f))**2
H=1+0.8*np.exp(-2j*np.pi*f);N=SZ/np.abs(H)**2
Pt=1.0;mu=brentq(lambda m:np.trapezoid(np.maximum(m-N,0),f)-Pt,N.min(),N.max()+10)
SX=np.maximum(mu-N,0);Cc=np.trapezoid(0.5*np.log2(1+SX/N),f)
fig,ax=plt.subplots(figsize=(5.2,3.2))
ax.plot(f,N,'k-',label=r'effective noise $S_Z/|H|^2$');ax.axhline(mu,color='r',ls='--',label=r'water level $\mu$')
ax.fill_between(f,N,np.maximum(N,mu),where=mu>N,color='c',alpha=.5,hatch='//',label=r'$S_X(f)$')
ax.set_xlim(-.5,.5);ax.set_ylim(0,round(N.max()*1.05));ax.set_xlabel(r'normalised frequency $f$');ax.set_ylabel('PSD');ax.legend(loc='upper center',ncol=1)
ax.set_xticks([-.5,-.25,0,.25,.5]);ax.set_xticklabels(['-0.50','-0.25','0.00','0.25','0.50']);ax.set_yticks(range(0,int(ax.get_ylim()[1])+1,5)) 
save(fig,'ch07_waterfill_cont',params=dict(alpha=a,h1=0.8,P=Pt,mu=mu))
print('mu',mu,'C',Cc,'active frac',(mu>N).mean(),'white C',0.5*np.log2(1+Pt/np.trapezoid(N,f)))
# AR(1) PSD and ACF
fig,axs=plt.subplots(1,2,figsize=(6.4,2.9))
k=np.arange(0,16)
for al,c,l in ((0.8,'r','-'),(-0.8,'b','--'),(0.0,'k',':')):
    axs[0].plot(k,al**k/(1-al**2),color=c,ls=l,marker='o',ms=3,label=rf'$\alpha={al}$')
    axs[1].plot(f,1/np.abs(1-al*np.exp(-2j*np.pi*f))**2,color=c,ls=l,label=rf'$\alpha={al}$')
axs[0].set_xlabel('lag $k$');axs[0].set_ylabel(r'$R_Z(k)/\sigma_W^2$');axs[0].set_xlim(0,15);axs[0].set_xticks([0,5,10,15]);axs[0].set_yticks([0,1,2,3]);axs[0].set_ylim(0,3);axs[0].legend()
axs[1].set_xlabel(r'frequency $f$ [cycles/sample]');axs[1].set_ylabel(r'$S_Z(f)/\sigma_W^2$');axs[1].set_xlim(-.5,.5);axs[1].set_xticks([-.5,-.25,0,.25,.5]);axs[1].set_xticklabels(['-0.50','-0.25','0.00','0.25','0.50']);axs[1].set_yscale('log');axs[1].set_ylim(0.1,30)
fig.tight_layout();save(fig,'ch07_ar1',params=dict(alphas=[0.8,-0.8,0]))
# Szego
n=300;al=0.7
r=al**np.arange(n)/(1-al**2);from scipy.linalg import toeplitz
ev=np.sort(np.linalg.eigvalsh(toeplitz(r)));w=np.linspace(-.5,.5,200001);S=1/np.abs(1-al*np.exp(-2j*np.pi*w))**2
q=np.sort(S);qq=q[((np.arange(n)+0.5)/n*len(q)).astype(int)]
fig,ax=plt.subplots(figsize=(5.2,3.2))
ax.plot((np.arange(n)+.5)/n,qq,'r-',label=r'$S_Z$ sorted (rearranged over $f\in[-\frac{1}{2},\frac{1}{2}]$)');ax.plot((np.arange(n)+.5)/n,ev,'k--',label=r'eigenvalues of $K_n$, $n=300$')
ax.set_xlim(0,1);ax.set_ylim(0,12);ax.set_xlabel('quantile $k/n$');ax.set_ylabel('value');ax.legend(loc='upper left');ax.set_yticks([0,3,6,9,12])
save(fig,'ch07_szego',params=dict(n=n,alpha=al))
for fn in (lambda x:np.log(x),lambda x:x**2):print('szego check',fn(ev).mean(),np.trapezoid(fn(S),w))
# multipath |H(f)|
fig,ax=plt.subplots(figsize=(5.2,3.0))
F=np.linspace(0,10,2000)  # MHz
tau=np.array([0,0.3,0.7])*1;amp=np.array([1,0.8,0.5]);ph=np.array([0,1.0,2.5])
Hm=sum(a*np.exp(1j*p)*np.exp(-2j*np.pi*F*t) for a,p,t in zip(amp,ph,tau))
ax.plot(F,20*np.log10(np.abs(Hm)),'r-');ax.set_xlim(0,10);ax.set_ylim(-20,10);ax.set_xticks([0,2,4,6,8,10]);ax.set_yticks([-20,-10,0,10])
ax.set_xlabel(r'frequency offset $f$ [MHz]');ax.set_ylabel(r'$|H(f)|$ [dB]')
ax.annotate('',xy=(6.2,-15),xytext=(6.2+1/0.7,-15),arrowprops=dict(arrowstyle='<->',lw=.8));ax.text(6.2+0.7,-13.2,r'$1/\tau_{\max}$',ha='center')
save(fig,'ch07_multipath',params=dict(tau_us=tau.tolist(),amp=amp.tolist(),phase=ph.tolist()))
