import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, numpy as np, datetime
from scipy.optimize import brentq
plt.rcParams.update({'font.size':10,'font.family':'serif','mathtext.fontset':'cm'})
now=datetime.datetime.now().isoformat();k=0.41
def meta(t,p):return {'Title':t,'Subject':'script: scripts/fig_audit_ch11_a4.py; created '+now+'; params: '+p,'Creator':'matplotlib'}
# Fig A: Coles wake
Pi=0.55;Rt=1000;B=5.0
W=lambda e:2*np.sin(np.pi*e/2)**2
yp=np.logspace(np.log10(30),np.log10(Rt),300);eta=yp/Rt
fig,ax=plt.subplots(1,2,figsize=(7.5,3.0))
e=np.linspace(0,1,200);ax[0].plot(e,W(e),'k-');ax[0].plot(e,2*e,'r--',lw=0.8)
ax[0].set_xlabel(r'$\eta=y/\delta$');ax[0].set_ylabel(r'$W(\eta)=2\sin^2(\pi\eta/2)$');ax[0].set_xticks([0,0.5,1]);ax[0].set_yticks([0,1,2])
ax[0].text(0.35,1.75,r'$W(1)=2$',fontsize=9)
ax[1].semilogx(yp,np.log(yp)/k+B,'k--',label=r'log law ($\Pi=0$)')
ax[1].semilogx(yp,np.log(yp)/k+B+Pi/k*W(eta),'r-',label=r'with wake, $\Pi=0.55$')
ax[1].annotate('',xy=(Rt,np.log(Rt)/k+B+2*Pi/k),xytext=(Rt,np.log(Rt)/k+B),arrowprops=dict(arrowstyle='<->',color='b'))
ax[1].text(280,np.log(Rt)/k+B+1.3,r'$2\Pi/\kappa=2.7$',color='b',fontsize=9)
ax[1].set_xlabel(r'$y^+$ ($\Re_\tau=1000$)');ax[1].set_ylabel(r'$U^+$');ax[1].set_xticks([30,100,1000]);ax[1].set_xticklabels(['30','100','1000'])
ax[1].legend(frameon=False,fontsize=8,loc='upper left')
fig.tight_layout();fig.savefig('figures/ch11_audit_coles_wake.pdf',metadata=meta('ch11 Coles wake','kappa=0.41,B=5,Pi=0.55,Re_tau=1000'))
# Fig B: friction laws
Re=np.logspace(3.5,8,200)
bl=0.3164*Re**-0.25
pr=np.array([brentq(lambda f:1/np.sqrt(f)-(2*np.log10(R*np.sqrt(f))-0.8),1e-4,1) for R in Re])
fig,ax=plt.subplots(figsize=(4.5,3.2))
ax.loglog(Re,bl,'k-',label='Blasius $0.3164\\,\\Re_D^{-1/4}$');ax.loglog(Re,pr,'r--',label='Prandtl (log) law')
ax.axvspan(4e3,1e5,color='0.9',zorder=0)
ax.set_xlabel(r'$\Re_D=U_bD/\nu$');ax.set_ylabel(r'$f$');ax.set_xlim(3e3,1e8);ax.set_xticks([1e4,1e5,1e6,1e7,1e8])
ax.set_yticks([3e-3,1e-2,5e-2]);ax.set_yticklabels(['0.003','0.01','0.05']);ax.minorticks_off()
ax.text(1.2e4,0.0035,'fit range',fontsize=8)
ax.legend(frameon=False,fontsize=8,loc='upper right')
fig.tight_layout();fig.savefig('figures/ch11_audit_blasius_prandtl.pdf',metadata=meta('ch11 Blasius vs Prandtl friction','Re 10^3.5-10^8'))
