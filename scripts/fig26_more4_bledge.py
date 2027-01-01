import numpy as np, figstyle as fs
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt
from scipy.optimize import brentq
def blas(fpp0,eta=np.linspace(0,12,2401)):
    return solve_ivp(lambda t,y:[y[1],y[2],-0.5*y[0]*y[2]],[0,12],[0,0,fpp0],t_eval=eta,rtol=1e-11,atol=1e-13)
a=brentq(lambda s:blas(s).y[1,-1]-1,0.3,0.36,xtol=1e-14);S=blas(a);eta,f,fp=S.t,S.y[0],S.y[1]
print('f"(0)',a,'f(eta)-eta at inf (=-delta*)',f[-1]-eta[-1],'v_e coeff',0.5*(eta[-1]*fp[-1]-f[-1]),'eta99',np.interp(0.99,fp,eta))
vU=0.5*(eta*fp-f)   # v/U * sqrt(Re_x)
nu,U,x=1.5e-5,10.,0.5;Re=U*x/nu;print('Re_x',Re,'delta*',1.7208*np.sqrt(nu*x/U),'v_e',U*0.8604/np.sqrt(Re),'v_e/U',0.8604/np.sqrt(Re),'d99',4.91*np.sqrt(nu*x/U))
fig,ax=plt.subplots(1,2,figsize=(7.4,3.2))
# streamlines in physical coords: psi = sqrt(nu U x) f(eta); y = sqrt(nu x/U) eta
xs=np.linspace(1e-4,1.0,400)*1.0;L=1.0
for y0,c,ls in [(0.5e-3,'k','-'),(1e-3,'r','--'),(2e-3,'b','-.'),(3e-3,'c',':')]:
    psi=U*y0   # streamline that is at height y0 far upstream equals psi=U*y0 (outer flow, displaced later)
    ys=[]
    for xx in xs:
        sc=np.sqrt(nu*xx/U);g=lambda e:np.sqrt(nu*U*xx)*np.interp(e,eta,f)-psi
        ys.append(sc*brentq(g,0,12) if g(12)>0 else np.nan)
    ax[0].plot(xs,np.array(ys)*1e3,c=c,ls=ls)
ax[0].plot(xs,4.91*np.sqrt(nu*xs/U)*1e3,'g-',lw=0.8,label=r'$\delta_{99}$');ax[0].plot(xs,1.7208*np.sqrt(nu*xs/U)*1e3,'m-.',lw=0.8,label=r'$\delta^*$')
ax[0].set_xlabel('$x$ (m)');ax[0].set_ylabel('$y$ (mm)');ax[0].set_ylim(0,8);ax[0].legend(fontsize=7)
ax[1].plot(vU,eta,'k-');ax[1].axvline(0.8604,c='r',ls='--',lw=0.8);ax[1].set_xlabel(r'$(v/U)\sqrt{\mathrm{Re}_x}$');ax[1].set_ylabel(r'$\eta=y\sqrt{U/\nu x}$');ax[1].set_ylim(0,8)
fig.tight_layout();fs.save(fig,'ch26_more4_bledge',params=dict(nu=nu,U=U))
