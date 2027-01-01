"""Rossby waves (phase and group speed) and gradient-wind balance; two figures."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
Om=7.292e-5; a=6.371e6; phi=np.radians(45); beta=2*Om*np.cos(phi)/a; f=2*Om*np.sin(phi); Ld=1e6
ild=lambda L: 1/L**2 if L else 0.
cp=lambda k,L: -beta/(k**2+ild(L)); cg=lambda k,L: beta*(k**2-ild(L))/(k**2+ild(L))**2; w=lambda k,L: -beta*k/(k**2+ild(L))
k0=2*np.pi/6e6; print('beta',beta,'f',f,'lam=6000km: cp,cg',cp(k0,None),cg(k0,None),'Ld=1000km',cp(k0,Ld),cg(k0,Ld),'T days',2*np.pi/abs(w(k0,None))/86400)
print('stationary lambda U=10',2*np.pi*np.sqrt(10/beta)/1e3,'km; ocean',beta/((2*np.pi/5e5)**2+1/5e4**2))
lam=np.logspace(6.3,7.6,300); k=2*np.pi/lam
fig,ax=plt.subplots(1,2,figsize=(8.8,3.4))
ax[0].semilogx(lam/1e3,cp(k,None),'k-',label=r'$c_p$, $L_d=\infty$'); ax[0].semilogx(lam/1e3,cg(k,None),'r--',label=r'$c_g$, $L_d=\infty$')
ax[0].semilogx(lam/1e3,cp(k,Ld),'b-.',label=r'$c_p$, $L_d=1000$ km'); ax[0].semilogx(lam/1e3,cg(k,Ld),'c:',label=r'$c_g$, $L_d=1000$ km')
ax[0].axhline(0,color='grey',lw=0.6); ax[0].set_xlabel(r'wavelength $\lambda_x=2\pi/k$ (km), $l=0$'); ax[0].set_ylabel(r'speed (m s$^{-1}$)'); ax[0].set_ylim(-40,40); ax[0].legend(fontsize=7,loc='upper right')
kk=np.linspace(1e-7,4e-6,300); ax[1].plot(kk*1e6,-w(kk,None)*86400/(2*np.pi),'k-',label=r'$L_d=\infty$'); ax[1].plot(kk*1e6,-w(kk,Ld)*86400/(2*np.pi),'b-.',label=r'$L_d=1000$ km')
ax[1].set_xlabel(r'zonal wavenumber $k$ ($10^{-6}$ m$^{-1}$)'); ax[1].set_ylabel(r'frequency $|\omega|/2\pi$ (cycles per day)'); ax[1].legend(fontsize=8); fig.subplots_adjust(wspace=0.3)
fs.save(fig,'ch28_more2_rossby',params=dict(beta=beta,Ld=Ld))
r=3e5; G=f*30; v=-f*r/2+np.sqrt((f*r/2)**2+r*G); Gm=f**2*r/4
print('cyclone vg=30: gradient',v,'ratio',v/30,'; anticyclone max G',Gm,'vg max',Gm/f,'speed',f*r/2)
Rg=np.linspace(0,2,400); s=np.linspace(0,0.25,200); fig,ax=plt.subplots(1,2,figsize=(8.8,3.4))
ax[0].plot(Rg,Rg,'k-',label='geostrophic'); ax[0].plot(Rg,-0.5+np.sqrt(0.25+Rg),'r--',label='cyclone (gradient wind)'); ax[0].plot(s,0.5-np.sqrt(0.25-s),'b-.',label='anticyclone (gradient wind)')
ax[0].plot([0.25],[0.5],'bo',ms=4); ax[0].set_xlim(0,1); ax[0].set_ylim(0,1); ax[0].set_xlabel(r'$|G|/(f^2r)$'); ax[0].set_ylabel(r'$|v|/(fr)$'); ax[0].legend(fontsize=7,loc='upper left')
Gs=np.linspace(0,Gm,100); Gc=np.linspace(0,4*Gm,200)
ax[1].plot(Gs/f,Gs/f,'k-',label='geostrophic'); ax[1].plot(Gc/f,-f*r/2+np.sqrt((f*r/2)**2+r*Gc),'r--',label='cyclone'); ax[1].plot(Gs/f,f*r/2-np.sqrt((f*r/2)**2-r*Gs),'b-.',label='anticyclone')
ax[1].plot([Gm/f],[f*r/2],'bo',ms=4); ax[1].set_xlabel(r'geostrophic speed $|G|/f$ (m s$^{-1}$)'); ax[1].set_ylabel(r'actual wind speed $|v|$ (m s$^{-1}$)'); ax[1].legend(fontsize=7,loc='lower right')
fig.subplots_adjust(wspace=0.3); fs.save(fig,'ch28_more2_gradwind',params=dict(f=f,r=r))
