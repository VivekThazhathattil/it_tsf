"""Audit figure ch10: Gaussian and sech^2 plane-jet profiles with the same half-width, and their difference."""
from figstyle import *
A=np.arccosh(np.sqrt(2)); a=np.log(2); e=np.linspace(0,4,801)
G=np.exp(-a*e**2); S=1/np.cosh(A*e)**2
fig,(ax,bx)=plt.subplots(1,2,figsize=(7.0,3.0))
ax.plot(e,G,'k-',label=r'Gaussian $e^{-\eta^2\ln2}$'); ax.plot(e,S,'r--',label=r'$\mathrm{sech}^2(A\eta)$, $A=0.881$')
ax.plot([1],[0.5],'bo',ms=4); ax.text(1.1,0.52,'half-width',color='b',fontsize=8.5)
ax.set_xlim(0,4); ax.set_ylim(0,1.05); ax.set_xticks([0,1,2,3,4]); ax.set_yticks([0,0.5,1])
ax.set_xlabel(r'$\eta=y/b$'); ax.set_ylabel(r'$f=U/U_c$'); ax.legend(loc='upper right')
bx.semilogy(e,S,'r--',label=r'$\mathrm{sech}^2$'); bx.semilogy(e,G,'k-',label='Gaussian')
bx.set_xlim(0,4); bx.set_ylim(1e-4,1.5); bx.set_xticks([0,1,2,3,4]); bx.set_yticks([1e-4,1e-2,1]); bx.set_xlabel(r'$\eta=y/b$'); bx.set_ylabel(r'$f$ (log scale)'); bx.legend(loc='lower left')
fig.tight_layout(); save(fig,'ch10_audit_jetprofiles',params=dict(A=A,note='max |diff|=0.049 near eta=1.9'))
