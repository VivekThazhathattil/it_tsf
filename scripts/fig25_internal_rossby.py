import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
# internal waves: omega/N = cos(theta), theta = angle of wavevector from horizontal; group velocity perpendicular to k
fig,ax=plt.subplots(1,2,figsize=(7.6,3.0)); ax=[ax[0],ax[1],None]
th=np.linspace(0,90,200); ax[0].plot(th,np.cos(np.radians(th)),'k-'); ax[0].set_xlabel(r'angle of wavevector from horizontal $\theta$ (deg)'); ax[0].set_ylabel(r'$\omega/N$'); ax[0].set_xlim(0,90)
# vectors: k, cp direction, cg direction at theta=40deg
t=np.radians(40); k=np.array([np.cos(t),np.sin(t)]); cg=np.array([np.sin(t),-np.cos(t)])
ax[1].annotate('',xy=k,xytext=(0,0),arrowprops=dict(arrowstyle='-|>',color='b')); ax[1].annotate('',xy=cg,xytext=(0,0),arrowprops=dict(arrowstyle='-|>',color='r'))
for s in np.linspace(-1.2,1.2,7):
    p=s*k*0.9; d=np.array([-k[1],k[0]]); ax[1].plot([p[0]-1.3*d[0],p[0]+1.3*d[0]],[p[1]-1.3*d[1],p[1]+1.3*d[1]],color='0.7',lw=0.6)
ax[1].text(k[0]+0.05,k[1],r'$\mathbf{k},\ \mathbf{c}_p$',color='b'); ax[1].text(cg[0]+0.05,cg[1]-0.1,r'$\mathbf{c}_g$',color='r'); ax[1].set_aspect('equal'); ax[1].set_xlim(-1.4,1.6);ax[1].set_ylim(-1.4,1.4); ax[1].set_xlabel('$x$ (horizontal)'); ax[1].set_ylabel('$z$ (up)')
fs.save(fig,'ch25_internal',params=dict(thetak=40))
fig,ax0=plt.subplots(figsize=(4.8,3.2)); ax=[None,None,ax0]
# Rossby waves: omega=-beta k/(k^2+l^2), beta=1.62e-11, l=0 and k scaling
beta=1.62e-11; kk=np.linspace(1e-7,2.5e-6,400); U0=0
for i,l in enumerate([0,1e-6,2e-6]):
    cx=-beta/(kk**2+l**2); cgx=beta*(kk**2-l**2)/(kk**2+l**2)**2
    ax[2].plot(2*np.pi/kk/1e6,cx,color='krb'[i],ls='-',label=r'$l=%d\times10^{-6}\,\mathrm{m^{-1}}$'%(l*1e6))
    ax[2].plot(2*np.pi/kk/1e6,cgx,color='krb'[i],ls='--')
ax[2].axhline(0,color='0.5',lw=0.5); ax[2].set_xlim(2,30); ax[2].set_ylim(-60,25)
ax[2].set_xlabel(r'zonal wavelength $2\pi/k$ ($10^3$ km)'); ax[2].set_ylabel('speed (m/s)'); ax[2].legend(fontsize=7,loc='lower right')
fs.save(fig,'ch25_rossby',params=dict(beta=beta))
