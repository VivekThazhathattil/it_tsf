from figstyle import *
from scipy.integrate import solve_ivp
# decay of homogeneous turbulence in k-eps; equilibrium relations
Ce1,Ce2=1.44,1.92
f=lambda t,s:[-s[1],-Ce2*s[1]**2/s[0]]
t=np.logspace(0,3,200); k0=1.0; e0=1.0
sol=solve_ivp(f,[0,1e3],[k0,e0],t_eval=t,rtol=1e-10,atol=1e-14)
t0=k0/e0/(Ce2-1)  # virtual origin so that k=k0(1+t/t0')^-n
n=1/(Ce2-1); tt=sol.t; kk=sol.y[0]
fig,ax=plt.subplots(1,2,figsize=(8.2,3.0))
a=ax[0]; a.loglog(tt,kk,'r-',label=r'$k$--$\varepsilon$ model'); 
for nn,ls in[(1.15,'--'),(1.3,'-.')]: a.loglog(tt,kk[-1]*(tt/tt[-1])**-nn,c='k',ls=ls,lw=.9,label=r'$t^{-%.2f}$'%nn)
a.loglog(tt,kk[-1]*(tt/tt[-1])**-n,c='b',ls=':',label=r'$t^{-1/(C_{\varepsilon2}-1)}=t^{-%.3f}$'%n)
a.set_xlabel(r'$t\,\varepsilon_0/k_0$'); a.set_ylabel(r'$k/k_0$'); a.legend(fontsize=8); a.set_xlim(1,1e3)
# log-layer consistency: kappa^2 = sigma_eps sqrt(Cmu)(Ce2-Ce1)
b=ax[1]; Cm=.09; ce1=np.linspace(1.2,1.8,100)
for se,ls in [(1.3,'-'),(1.0,'--')]: b.plot(ce1,np.sqrt(se*np.sqrt(Cm)*(Ce2-ce1)),c='r' if se==1.3 else 'b',ls=ls,label=r'$\sigma_\varepsilon=%.1f$'%se)
b.axhline(.41,c='k',ls=':',lw=.8); b.plot([1.44],[np.sqrt(1.3*.3*(.48))],'ko'); b.set_xlabel(r'$C_{\varepsilon1}$'); b.set_ylabel(r'$\kappa$'); b.legend(fontsize=8); b.set_ylim(0.2,0.7); kap=.41
fig.tight_layout(); save(fig,'ch12_keps_decay',params=dict(Ce1=Ce1,Ce2=Ce2,Cmu=Cm,kappa=kap,note='model curves'))
