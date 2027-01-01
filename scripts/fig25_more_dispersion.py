from figstyle import *
g=9.81; sg=0.073; rho=1000.   # surface tension quoted from memory
k=np.logspace(0,np.log10(2e4),2000); lam=2*np.pi/k
w=np.sqrt(g*k+sg*k**3/rho); cp=w/k; cg=np.gradient(w,k)
im=np.argmin(cp); print('min cp',cp[im],'at lam [cm]',lam[im]*100,'theory',(4*g*sg/rho)**.25,2*np.pi/np.sqrt(rho*g/sg)*100)
fig,ax=plt.subplots(1,2,figsize=(7.0,2.9))
ax[0].loglog(lam,cp,'k',label=r'$c_p$'); ax[0].loglog(lam,cg,'r--',label=r'$c_g$'); ax[0].loglog(lam,np.sqrt(g*lam/(2*np.pi)),'k:',lw=0.8,label=r'gravity only $c_p$')
ax[0].set_xlabel(r'wavelength $\lambda$ (m)'); ax[0].set_ylabel('speed (m/s)'); ax[0].legend(fontsize=8,loc='upper left'); ax[0].set_xlim(3e-4,10); ax[0].set_ylim(0.1,4)
kh=np.logspace(-2,1.3,400); wh=np.sqrt(kh*np.tanh(kh)); cph=wh/kh; cgh=np.gradient(wh,kh)   # units sqrt(g h)
ax[1].semilogx(kh,cph,'k',label=r'$c_p/\sqrt{gh}$'); ax[1].semilogx(kh,cgh,'r--',label=r'$c_g/\sqrt{gh}$'); ax[1].semilogx(kh,1/np.sqrt(kh),'b:',lw=0.9,label=r'deep $c_p$')
ax[1].set_xlabel(r'$kh=2\pi h/\lambda$'); ax[1].set_ylabel(r'speed$/\sqrt{gh}$'); ax[1].set_ylim(0,1.2); ax[1].legend(fontsize=8,loc='lower left')
fig.tight_layout(); save(fig,'ch25_more_dispersion',params=dict(g=g,sigma=sg,rho=rho))
print('swell T=12: lam',g*144/(2*np.pi),'cp',g*12/(2*np.pi))
