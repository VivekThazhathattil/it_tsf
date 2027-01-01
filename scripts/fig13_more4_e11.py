"""ch13 more4: 1-D longitudinal spectrum E11(k1) from the 3-D spectrum E(kappa): E11=int_{k1}^inf E/kappa (1-k1^2/kappa^2) dkappa."""
from figstyle import *
from scipy.integrate import trapezoid, quad
from fig13_more4_slope import model
L, eta = 1e4, 1.0
kap = np.logspace(-5, 1.2, 20000); E = model(kap, L, eta)
k1 = np.logspace(-4.5, 0.8, 300)
def e11(q):
    m = kap >= q; kk = kap[m]; return trapezoid(E[m]/kk*(1-q**2/kk**2), kk)
E11 = np.array([e11(q) for q in k1])
# exact tail beyond kap max is negligible (exp(-5.2*kap) at kap=16)
ke = trapezoid(E, kap); eps_E = 2*trapezoid(kap**2*E, kap)
kk1 = np.logspace(-6, 1.2, 40000); E11f = np.array([e11(q) for q in kk1[::40]])
print('int E = k = %.4f ; 3/2 int E11 dk1 = %.4f' % (ke, 1.5*trapezoid(E11f, kk1[::40])))
print('int k1^2 E11 = %.5g ; (2/15) int kap^2 E = %.5g' % (trapezoid(kk1[::40]**2*E11f, kk1[::40]), 2/15*trapezoid(kap**2*E, kap)))
print('power law ratio 18/55 =', 18/55, ' times C=1.5 ->', 18/55*1.5)
i = np.argmin(np.abs(k1-0.02)); print('E11 k^{5/3}/(C1) at k1 eta = 0.02, 0.1:', E11[i]*k1[i]**(5/3)/(18/55*1.5), E11[np.argmin(np.abs(k1-0.1))]*0.1**(5/3)/(18/55*1.5))
fig, ax = plt.subplots(1, 2, figsize=(9, 3.3))
ax[0].loglog(kap, E, 'k-', label=r'$E(\kappa)$'); ax[0].loglog(k1, E11, 'r--', label=r'$E_{11}(\kappa_1)$'); ax[0].loglog(kap[(kap>1e-3)&(kap<0.1)], 1.5*kap[(kap>1e-3)&(kap<0.1)]**(-5/3)*3, 'b:', lw=1)
ax[0].set_xlim(1e-5, 10); ax[0].set_ylim(1e-6, 1e8); ax[0].set_xlabel(r'$\kappa\eta$ or $\kappa_1\eta$'); ax[0].set_ylabel(r'spectra in units $\varepsilon^{2/3}\eta^{5/3}$'); ax[0].legend(loc='lower left')
ax[1].semilogx(kap, E*kap**(5/3)/1.5, 'k-', label=r'$\kappa^{5/3}E/C$'); ax[1].semilogx(k1, E11*k1**(5/3)/1.5, 'r--', label=r'$\kappa_1^{5/3}E_{11}/C$'); ax[1].axhline(18/55, color='b', ls=':', label='18/55'); ax[1].set_ylim(0, 1.2)
ax[1].set_xlabel(r'$\kappa\eta$ or $\kappa_1\eta$'); ax[1].set_ylabel('compensated spectra'); ax[1].legend(loc='center left')
fig.tight_layout(); save(fig, 'ch13_more4_e11', params=dict(L_over_eta=L))
