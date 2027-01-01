"""Second-order longitudinal structure function from the 3D spectrum: S2(r)=4 int E(k)[1/3-(sin kr - kr cos kr)/(kr)^3] dk, Pope model."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
from scipy.special import gamma as G
from scipy.integrate import quad
from pope2 import E_pope
# pure power law constants
I=quad(lambda x: x**(-5/3)*(1/3-(np.sin(x)-x*np.cos(x))/x**3),0,np.inf,limit=500)[0]
print('4*I=',4*I,' (27/55)Gamma(1/3)=',27/55*G(1/3),' C2 for C=1.5:',4*I*1.5,' C1=18/55 C',18/55*1.5)
eps=1.;nu=1.;L=300.; k=np.logspace(-5,1.0,40000); E=E_pope(k,eps,nu,L)
def S2(r): x=k*r; return 4*np.trapezoid(E*(1/3-(np.sin(x)-x*np.cos(x))/x**3),k)
def S2x(r): x=np.maximum(k*r,1e-8); w=np.where(x<1e-2,x**2/30-x**4/840,1/3-(np.sin(x)-x*np.cos(x))/x**3); return 4*np.trapezoid(E*w,k)
r=np.logspace(-1,3.3,200); s2=np.array([S2x(rr) for rr in r]); up2=2*np.trapezoid(E,k)/3
print('u2',up2,'2u2',2*up2,'S2(1e3)/(2u2)',S2x(2000)/(2*up2))
ins=2.0*(eps*r)**(2/3); 
fig,ax=plt.subplots(1,2,figsize=(8.8,3.5))
ax[0].loglog(r,s2,'k-',label=r'$S_2(r)$ from the model spectrum'); ax[0].loglog(r,ins,'r--',label=r'$C_2(\varepsilon r)^{2/3}$, $C_2=1.97$'); ax[0].loglog(r,(np.trapezoid(k**2*E,k)*2/15)*r**2,'b-.',label=r'$\langle(\partial_xu)^2\rangle r^2$')
ax[0].axhline(2*up2,color='c',ls=':',label=r'$2u^{\prime2}$'); ax[0].set_xlabel(r'$r/\eta$'); ax[0].set_ylabel(r'$S_2/(\varepsilon\eta)^{2/3}$'); ax[0].legend(fontsize=7,loc='upper center',bbox_to_anchor=(0.5,-0.2),ncol=2); ax[0].set_ylim(1e-2,3e2)
ax[1].semilogx(r,s2/(eps*r)**(2/3),'k-',label=r'$S_2/(\varepsilon r)^{2/3}$'); ax[1].axhline(1.97,color='r',ls='--',lw=0.9,label='$C_2=1.97$')
# spectral compensated for comparison: 1D E11 plateau 0.49
ax[1].set_xlabel(r'$r/\eta$'); ax[1].set_ylabel('compensated structure function'); ax[1].set_ylim(0,2.4); ax[1].legend(fontsize=8,loc='lower center',bbox_to_anchor=(0.5,1.0),ncol=2)
rp=r[np.argmax(s2/(eps*r)**(2/3))]; print('max compensated',np.max(s2/(eps*r)**(2/3)),'at r/eta',rp)
for rr in (10,30,100,300): print(rr,S2x(rr)/(eps*rr)**(2/3))
fig.subplots_adjust(wspace=0.3); fs.save(fig,'ch29_more2_sf',params=dict(L_over_eta=L))
