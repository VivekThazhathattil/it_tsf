from figstyle import *
from scipy.integrate import trapezoid as tz
# model isotropic correlation: f=exp(1-sqrt(1+(r/a)^2)) (smooth at 0, exponential tail); g from continuity g=f+r f'/2
a=1.0;r=np.linspace(0,30,300001);s=np.sqrt(1+(r/a)**2);f=np.exp(1-s);fp=-f*r/(a*a*s);g=f+0.5*r*fp
L11=tz(f,r);L22=tz(g,r);lf=np.sqrt(2)*a;lg=lf/np.sqrt(2)
print('L11',L11,'L22',L22,'ratio',L22/L11,'lf',lf)
h=1e-3;rr=np.array([0,h]);fh=np.exp(1-np.sqrt(1+(rr/a)**2));print('f_f from finite diff',h/np.sqrt(1-fh[1]))
fig,ax=plt.subplots(1,2,figsize=(6.8,2.9))
rp=np.linspace(0,4.5,400);F=np.exp(1-np.sqrt(1+(rp/a)**2));G=F+0.5*rp*(-F*rp/(a*a*np.sqrt(1+(rp/a)**2)))
ax[0].plot(rp,F,'k-',label=r'$f(r)$');ax[0].plot(rp,G,'r--',label=r'$g(r)=f+\frac{r}{2}f^\prime$')
ax[0].plot(rp,np.clip(1-rp**2/lf**2,-1,1),'k:',lw=1);ax[0].plot(rp,np.clip(1-rp**2/lg**2,-1,1),'r:',lw=1)
ax[0].plot([lf],[0],'ko',ms=4);ax[0].plot([lg],[0],'ro',ms=4);ax[0].axhline(0,color='gray',lw=0.5)
ax[0].text(lf+0.05,0.07,r'$\lambda_f$',fontsize=9);ax[0].text(lg-0.55,0.07,r'$\lambda_g$',fontsize=9)
ax[0].set_xlim(0,4.5);ax[0].set_ylim(-0.3,1.05);ax[0].set_xlabel(r'$r/a$');ax[0].set_ylabel(r'correlation coefficient');ax[0].legend(fontsize=8,loc='upper right')
ax[1].plot(r,np.cumsum(f)*(r[1]-r[0])/L11,'k-',label=r'$\int_0^r f\,\mathrm{d}r/L_{11}$');ax[1].plot(r,np.cumsum(g)*(r[1]-r[0])/L11,'r--',label=r'$\int_0^r g\,\mathrm{d}r/L_{11}$')
ax[1].axhline(1,color='gray',lw=0.5);ax[1].axhline(0.5,color='gray',lw=0.5);ax[1].set_xlim(0,12);ax[1].set_ylim(0,1.1);ax[1].set_xlabel(r'$r/a$');ax[1].set_ylabel('running integral');ax[1].legend(fontsize=8,loc='center right')
fig.tight_layout();save(fig,'ch13_correlation_fg',params=dict(model='f=exp(1-sqrt(1+(r/a)^2))',a=a))
# Taylor hypothesis: random-sweeping error model
rng=np.random.default_rng(1);tau=np.linspace(0,6,300);fig,ax=plt.subplots(figsize=(4.8,3.1))
fexp=lambda r:np.exp(1-np.sqrt(1+(r/a)**2))
ax.plot(tau,fexp(tau),'k-',lw=2,label=r'true $f(r)$')
for i,I in enumerate([0.1,0.3,0.6]):
    u=rng.normal(0,I,200000);Rt=[np.mean(fexp(np.abs(1+u)*t)) for t in tau]   # U=1,L~a
    ax.plot(tau,Rt,color=list(C.values())[i+1],ls=LS[i+1],label=r'$u_{rms}/U=%.1f$'%I)
ax.set_xlabel(r'$r/a=U\tau/a$');ax.set_ylabel(r'$R(\tau)/R(0)$');ax.set_xlim(0,6);ax.set_ylim(0,1.05);ax.legend(fontsize=8)
fig.tight_layout();save(fig,'ch13_taylor_hypothesis',params=dict(model='random sweeping, Gaussian u1, U=1',intensities=[0.1,0.3,0.6]))
