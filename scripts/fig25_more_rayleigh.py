from figstyle import *
from scipy.integrate import cumulative_trapezoid as ct
r=np.linspace(1e-4,6,6000); G1=2*np.pi; rc=1.0; rho=1.0
Gam=lambda r:(1-np.exp(-r**2/rc**2))*G1                      # circulation/(1) per r: Gamma(r)=2 pi r u_theta
u=Gam(r)/(2*np.pi*r); dp=rho*u**2/r; p=-(np.trapezoid(dp,r)-ct(dp,r,initial=0))   # p(inf)=0, dp/dr=rho u^2/r
dP0=-p[0]; I=np.trapezoid((1-np.exp(-r**2))**2/r**3,r); print('p(0)-p(inf)',dP0,'num coef',dP0/(rho*G1**2/(4*np.pi**2*rc**2)))
Gb=lambda r:(1-np.exp(-r**2))-0.5*(1-np.exp(-(r/2)**2)); Gbs=Gb(r); unst=np.gradient(Gbs**2,r)<0
print('unstable r range',r[unst].min(),r[unst].max())
fig,ax=plt.subplots(1,3,figsize=(7.4,2.5))
ax[0].plot(r,u/u.max(),'k',label=r'$u_\theta/u_{\max}$'); ax[0].plot(r,p/dP0,'r--',label=r'$(p-p_\infty)/\Delta p_0$'); ax[0].axhline(0,color='0.6',lw=0.6)
ax[0].set_xlabel(r'$r/r_c$'); ax[0].set_ylabel('normalised'); ax[0].legend(fontsize=8,loc='upper right')
ax[1].plot(r,(Gam(r)/G1)**2,'k',label='Lamb--Oseen'); ax[1].set_xlabel(r'$r/r_c$'); ax[1].set_ylabel(r'$\Gamma(r)^2/\Gamma_\infty^2$'); ax[1].legend(fontsize=8,loc='lower right')
ax[2].plot(r,Gbs**2,'b'); ax[2].axvspan(r[unst].min(),6,color='r',alpha=0.2); ax[2].set_xlabel(r'$r/r_c$'); ax[2].set_ylabel(r'$\Gamma(r)^2$ (arb. units)')
ax[2].text(3.3,0.4,'unstable',color='r',fontsize=8)
fig.tight_layout(); save(fig,'ch25_more_rayleigh',params=dict(rc=rc))
