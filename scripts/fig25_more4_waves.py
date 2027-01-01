import numpy as np, figstyle as fs
from scipy.optimize import brentq
import matplotlib.pyplot as plt
g,rho,sg,h=9.81,1000.,0.072,10.   # water layer 10 m deep; sigma assumed 0.072 N/m
def om2(k,hh=h,s=sg):return (g*k+s*k**3/rho)*np.tanh(k*hh)
def cp(k):return np.sqrt(om2(k))/k
def cg(k,e=1e-6):return (np.sqrt(om2(k*(1+e)))-np.sqrt(om2(k*(1-e))))/(2*k*e)
print('lambda_min speed',2*np.pi*np.sqrt(sg/(rho*g)),'cmin',(4*g*sg/rho)**0.25)
rows=[]
for lam in (0.01,0.017,0.1,1,10,100,1000):
    k=2*np.pi/lam;c=cp(k);cgv=cg(k);cd=np.sqrt(g/k);cs=np.sqrt(g*h);cdc=np.sqrt(g/k+sg*k/rho)
    rows.append((lam,k*h,c,cd,cdc,cs,cgv,cgv/c));print('lam=%g kh=%.3g cp=%.4g deep=%.4g deepcap=%.4g shallow=%.4g cg=%.4g cg/cp=%.3f'%rows[-1],'errdeep %.1f%% errshallow %.1f%%'%(100*(cd/c-1),100*(cs/c-1)))
lam=np.logspace(-3,3.5,600);k=2*np.pi/lam
fig,ax=plt.subplots(figsize=(5.2,3.4))
ax.loglog(lam,cp(k),'k-',label=r'exact $c_p$');ax.loglog(lam,np.sqrt(g/k),'r--',label=r'deep gravity $\sqrt{g/k}$')
ax.loglog(lam,np.sqrt(g*h)+0*lam,'b-.',label=r'shallow $\sqrt{gh}$');ax.loglog(lam,np.sqrt(sg*k/rho),'c:',label=r'capillary $\sqrt{\sigma k/\rho}$')
ax.loglog(lam,cg(k),'m',ls=(0,(5,1,1,1,1,1)),label=r'exact $c_g$')
ax.set_ylim(0.1,30);ax.set_xlabel(r'wavelength $\lambda$ (m)');ax.set_ylabel('speed (m/s)');ax.legend(fontsize=7,loc='upper left')
fig.tight_layout();fs.save(fig,'ch25_more4_waves',params=dict(h=h,sigma=sg))
