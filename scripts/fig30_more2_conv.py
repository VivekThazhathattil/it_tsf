"""ch30 more2: space-time correlation ridge and k-dependent convection velocity."""
from figstyle import *
k=np.linspace(0.02,12,4000); k0=2.0
E=np.exp(-np.log(k/k0)**2/(2*0.5**2))/k          # band-limited (premultiplied lognormal) spectrum
c=10+10/(1+(k/k0)**2)                              # c(k)/u_tau: larger scales travel faster
Tdec=1.5
def R(dx,tau): return np.trapezoid(E[None,None,:]*np.cos(k[None,None,:]*(dx[:,None,None]-c[None,None,:]*tau[None,:,None]))*np.exp(-tau[None,:,None]/Tdec),k,axis=2)
dx=np.linspace(-1,10,600); tau=np.linspace(0,0.3,31); Rm=R(dx,tau); Rm/=Rm[:,0].max()
ridge=dx[np.argmax(Rm,axis=0)]
cE=np.trapezoid(E*c,k)/np.trapezoid(E,k); c2=np.trapezoid(E*k**2*c,k)/np.trapezoid(E*k**2,k)
sl=np.polyfit(tau[1:6],ridge[1:6],1)[0]
print('E-weighted',cE,'k2-weighted',c2,'ridge slope (small tau)',sl,'overall ridge', ridge[-1]/tau[-1])
fig,ax=plt.subplots(1,2,figsize=(7.4,3.1))
ax[0].plot(k,c,'k-',label=r'$c(k)$');ax[0].axhline(cE,color='r',ls='--',label=r'$E$-weighted mean %.1f'%cE);ax[0].axhline(c2,color='b',ls='-.',label=r'$k^2E$-weighted mean %.1f'%c2)
ax[0].set_xlabel(r'$k\,\ell$ (wavenumber, $\ell$ = reference length)');ax[0].set_ylabel(r'$c(k)/u_\tau$');ax[0].legend(fontsize=8);ax[0].set_ylim(8,21)
X,T=np.meshgrid(dx,tau);cs=ax[1].contour(X,T,Rm.T,levels=[0.2,0.4,0.6,0.8],colors='k',linewidths=0.8)
ax[1].plot(ridge,tau,'r--',label='ridge');ax[1].plot(c2*tau,tau,'b-.',label=r'$\Delta x=c_{k^2}\tau$')
ax[1].set_xlim(-1,6);ax[1].set_xlabel(r'$\Delta x/\ell$');ax[1].set_ylabel(r'$\tau u_\tau/\ell$');ax[1].legend(fontsize=8)
fig.tight_layout();save(fig,'ch30_more2_conv',params=dict(k0=k0,Tdec=Tdec))
