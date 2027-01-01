"""Rayleigh-Taylor growth rate with surface tension: heavy fluid above light fluid."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
g=9.81
def sig(k,r1,r2,gam): s2=k*((r1-r2)*g-gam*k**2)/(r1+r2); return np.sqrt(np.maximum(s2,0))
fig,ax=plt.subplots(1,2,figsize=(8.8,3.4)); lam=np.logspace(-3.3,-0.7,400); k=2*np.pi/lam
r1,r2,gam=1000.,1.2,0.072; A=(r1-r2)/(r1+r2); kc=np.sqrt((r1-r2)*g/gam); km=kc/np.sqrt(3); sm=np.sqrt(2/3*A*g*km)
print('A',A,'kc',kc,'lam_c',2*np.pi/kc,'lam_m',2*np.pi/km,'sigma_max',sm,'efold ms',1e3/sm)
ax[0].loglog(lam*100,sig(k,r1,r2,gam),'k-',label='water over air, with surface tension'); ax[0].loglog(lam*100,np.sqrt(A*g*k),'r--',label=r'no surface tension $\sqrt{Agk}$')
ax[0].loglog(lam*100,sig(k,1000.,800.,0.03),'b-.',label='water over oil')
ax[0].axvline(2*np.pi/kc*100,color='grey',ls=':',lw=0.8); ax[0].set_xlabel(r'wavelength $\lambda$ (cm)'); ax[0].set_ylabel(r'growth rate $\sigma$ (s$^{-1}$)'); ax[0].legend(fontsize=7,loc='lower left'); ax[0].set_ylim(1,300)
At=np.linspace(-1,1,401); ax[1].plot(At[At>=0],np.sqrt(At[At>=0]),'k-',label=r'growth rate $\sigma$ ($A>0$)')
ax[1].plot(At[At<=0],np.sqrt(-At[At<=0]),'r--',label=r'wave frequency $\omega$ ($A<0$)')
ax[1].axvline(0,color='grey',lw=0.6); ax[1].set_xlabel(r'Atwood number $A$ (positive: heavy fluid on top)'); ax[1].set_ylabel(r'rate$/\sqrt{gk}$ (no surface tension)'); ax[1].legend(fontsize=7,loc='upper center')
ax[1].set_ylim(0,1.25); fig.subplots_adjust(wspace=0.3)
fs.save(fig,'ch27_more2_rt',params=dict(r1=r1,r2=r2,gamma=gam))
