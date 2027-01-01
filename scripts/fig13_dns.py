from figstyle import *
Re=np.logspace(2,8,60);dx=Re**-.75
fig,ax=plt.subplots(1,2,figsize=(6.8,2.8))
ax[0].loglog(Re,Re**2.25,'r-',label=r'grid points $N^3\sim\Re^{9/4}$');ax[0].loglog(Re,Re**.75,'k--',label=r'time steps $\sim\Re^{3/4}$ (CFL)');ax[0].loglog(Re,Re**3,'b-.',label=r'total cost $\sim\Re^{3}$')
ax[0].set_xlabel(r'$\Re_0=u_0\ell_0/\nu$');ax[0].set_ylabel('count (prefactor 1)');ax[0].legend(fontsize=6,loc='upper left');ax[0].set_xlim(1e2,1e8)
ax[1].loglog(Re,dx,'k--',label=r'CFL: $\Delta t\sim\Delta x$');ax[1].loglog(Re,dx**2*Re/2,'r-',label=r'viscous: $\Delta t\sim\Delta x^2\Re/2$')
ax[1].set_xlabel(r'$\Re_0$');ax[1].set_ylabel(r'$\Delta t\,u_0/\ell_0$');ax[1].legend(fontsize=7);ax[1].set_xlim(1e2,1e8)
fig.tight_layout();save(fig,'ch13_dns_cost',params=dict(note='pure scalings, prefactors set to 1'))
N=64;j=np.arange(N+1);y=np.cos(np.pi*j/N);fig,ax=plt.subplots(figsize=(5.2,1.4));ax.plot(y,np.zeros_like(y),'k|',ms=14);ax.plot(np.linspace(-1,1,N+1),np.ones(N+1)*0.5,'b|',ms=14)
ax.set_yticks([0,0.5]);ax.set_yticklabels(['Chebyshev','uniform']);ax.set_ylim(-0.4,0.9);ax.set_xlim(-1.02,1.02);ax.set_xlabel(r'$y/h$ (wall-normal coordinate, walls at $\pm1$)')
fig.tight_layout();save(fig,'ch13_chebyshev_points',params=dict(N=N))
for Ret,Nc in [(180,128)]:print('y1+ Ret=180 N=128',(1-np.cos(np.pi/Nc))*Ret,'max dy+',np.pi/Nc*Ret)
