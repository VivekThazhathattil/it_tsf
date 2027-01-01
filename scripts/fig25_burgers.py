import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
nu=1.0; al=1.0; aB=np.sqrt(4*nu/al)
fig,ax=plt.subplots(1,2,figsize=(8.4,3.3))
x=np.linspace(1e-3,4,800)           # x=r/aB
ax[0].plot(x,(1-np.exp(-x**2))/x/ (1-np.exp(-1.2564))*x[np.argmin(abs(x-1.1209))]*0+ (1-np.exp(-x**2))/x/np.max((1-np.exp(-x**2))/x),'k-',label=r'$u_\theta/u_{\max}$')
ax[0].plot(x,np.exp(-x**2),'r--',label=r'$\omega_z/\omega_0$')
ax[0].plot(x,np.where(x<1.1209,x/1.1209,1.1209/x),'b:',label=r'Rankine $u_\theta/u_{\max}$ (same $r_c$)')
ax[0].axvline(1.1209,color='0.6',lw=0.8); ax[0].text(1.15,0.05,r'$r_c=1.12\,a_B$',fontsize=8)
ax[0].set_xlabel(r'$r/a_B,\ a_B=\sqrt{4\nu/\alpha}$'); ax[0].set_ylabel('normalised profile'); ax[0].legend(fontsize=8)
t=np.linspace(0,4,400)
for i,a0 in enumerate([0.5,2.0,4.0]):
    a2=4*nu/al+(a0**2*0+ (a0*aB)**2-4*nu/al)*np.exp(-al*t)
    ax[1].plot(al*t,1.1209*np.sqrt(a2)/np.sqrt(nu/al),color='krb'[i],ls=fs.LS[i],label=r'Burgers, $a_0/a_B=%.1f$'%a0)
    ax[1].plot(al*t,1.1209*np.sqrt((a0*aB)**2+4*nu*t)/np.sqrt(nu/al),color='krb'[i],ls=fs.LS[i],lw=0.7,alpha=0.6)
ax[1].axhline(1.1209*2,color='0.5',ls=':')
ax[1].set_xlabel(r'$\alpha t$'); ax[1].set_ylabel(r'$r_c\,/\sqrt{\nu/\alpha}$'); ax[1].legend(fontsize=8,loc='upper left')
ax[1].set_ylim(0,6)
fs.save(fig,'ch25_burgers',params=dict(nu=nu,alpha=al))
