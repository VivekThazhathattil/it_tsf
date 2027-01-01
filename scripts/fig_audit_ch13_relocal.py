import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, numpy as np, datetime
plt.rcParams.update({'font.size':10,'font.family':'serif','mathtext.fontset':'cm'})
now=datetime.datetime.now().isoformat()
x=np.logspace(-2,4,400)            # l/eta
xi=x[x>=1];xv=x[x<=1]
fig,(a,b)=plt.subplots(1,2,figsize=(7.4,3.4))
# velocity difference in units of u_eta: inertial (l/eta)^(1/3), viscous l/eta
a.loglog(xi,xi**(1/3),'k-',label=r'inertial: $u\propto\ell^{1/3}$')
a.loglog(xv,xv,'r--',label=r'viscous: $u\propto\ell$')
a.axvline(1,color='b',ls='-.',lw=1)
a.set_xlabel(r'$\ell/\eta$');a.set_ylabel(r'$u(\ell)/u_\eta$')
a.set_xlim(1e-2,1e4);a.set_ylim(1e-2,1e2);a.set_xticks([1e-2,1,1e2,1e4]);a.set_yticks([1e-2,1,1e2]);a.legend(fontsize=8,loc='upper left',frameon=False)
b.loglog(xi,xi**(4/3),'k-',label=r'inertial: $\mathrm{Re}_\ell\propto\ell^{4/3}$')
b.loglog(xv,xv**2,'r--',label=r'viscous: $\mathrm{Re}_\ell\propto\ell^{2}$')
b.axvline(1,color='b',ls='-.',lw=1);b.axhline(1,color='g',ls=':',lw=1)
b.set_xlabel(r'$\ell/\eta$');b.set_ylabel(r'$\mathrm{Re}_\ell=u(\ell)\ell/\nu$')
b.set_xlim(1e-2,1e4);b.set_ylim(1e-4,1e6);b.set_xticks([1e-2,1,1e2,1e4]);b.set_yticks([1e-4,1,1e6]);b.legend(fontsize=8,loc='upper left',frameon=False)
fig.tight_layout()
fig.savefig('figures/ch13_audit_relocal.pdf',metadata={'Title':'ch13 local Reynolds number vs scale','Subject':'script: scripts/fig_audit_ch13_relocal.py; created '+now+'; params: u_eta=(nu eps)^(1/4), Re_l=(l/eta)^(4/3) inertial, (l/eta)^2 viscous','Creator':'matplotlib'})
