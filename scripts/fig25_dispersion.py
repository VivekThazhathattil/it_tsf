import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
g=9.81; sig=0.0728; rho=1000.
# (a) finite depth gravity waves: c/sqrt(gh), cg/c vs kh
kh=np.logspace(-2,1.3,400); om2=kh*np.tanh(kh)       # omega^2 h/g
c=np.sqrt(np.tanh(kh)/kh)
cg=0.5*c*(1+2*kh/np.sinh(2*kh))
fig,axx=plt.subplots(figsize=(4.6,3.3)); ax=[axx,None]
ax[0].semilogx(kh,c,'k-',label=r'$c_p/\sqrt{gh}$')
ax[0].semilogx(kh,cg,'r--',label=r'$c_g/\sqrt{gh}$')
ax[0].semilogx(kh,np.sqrt(1/kh),'b:',label=r'deep: $c_p=\sqrt{g/k}$')
ax[0].set_ylim(0,1.15); ax[0].set_xlabel('$kh$'); ax[0].set_ylabel(r'speed$/\sqrt{gh}$'); ax[0].legend(fontsize=8)
fs.save(fig,'ch25_dispersion_depth',params=dict(g=g))
fig,axx=plt.subplots(figsize=(4.6,3.3)); ax=[None,axx]
# (b) gravity-capillary, deep water
lam=np.logspace(-3.3,1,600); k=2*np.pi/lam
cp=np.sqrt(g/k+sig*k/rho); cgr=(g+3*sig*k**2/rho)/(2*k*cp)
ax[1].loglog(lam*100,cp*100,'k-',label='$c_p$'); ax[1].loglog(lam*100,cgr*100,'r--',label='$c_g$')
ax[1].loglog(lam*100,np.sqrt(g/k)*100,'b:',label='gravity only'); ax[1].loglog(lam*100,np.sqrt(sig*k/rho)*100,'g-.',label='capillary only')
km=np.sqrt(rho*g/sig); cm=(4*g*sig/rho)**0.25; print('km',km,'lam_m cm',200*np.pi/km,'cmin cm',cm*100)
ax[1].plot(200*np.pi/km,cm*100,'ro',ms=4)
ax[1].set_xlabel(r'wavelength $\lambda$ (cm)'); ax[1].set_ylabel('speed (cm/s)'); ax[1].set_ylim(10,1e3); ax[1].legend(fontsize=8)
fs.save(fig,'ch25_dispersion_cap',params=dict(g=g,sigma=sig,rho=rho))
