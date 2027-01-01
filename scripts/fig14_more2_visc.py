"""nu_T/nu = SGS dissipation / resolved molecular dissipation, as function of kc*eta (ch14 more2)."""
from figstyle import *
from scipy.integrate import cumulative_trapezoid as cumtr
def pope(k, L, eta, eps=1.0, C=1.5, p0=2, cL=6.78, beta=5.2, ce=0.40):
    fL = (k*L/np.sqrt((k*L)**2+cL))**(5/3+p0); fe = np.exp(-beta*(((k*eta)**4+ce**4)**0.25-ce)); return C*eps**(2/3)*k**(-5/3)*fL*fe
eps = 1.0; eta = 1e-3; L = 1e3*eta; nu = eta**(4/3)
k = np.logspace(np.log10(0.05/L), np.log10(30/eta), 40000); E = pope(k, L, eta)
resd = cumtr(2*nu*k**2*E, k, initial=0); Pi = eps-resd; keta = k*eta
r = Pi/np.maximum(resd, 1e-30)
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.0)); sel = (keta > 0.02) & (keta < 3)
ax[0].loglog(keta[sel], r[sel], 'k', label=r'$\nu_T/\nu=\Pi(\kappa_c)/\varepsilon_{\rm res}$ (model spectrum)')
ax[0].loglog(keta[sel], 0.4444*keta[sel]**(-4/3), 'r--', label=r'$\frac{2}{3C}(\kappa_c\eta)^{-4/3}$'); ax[0].axhline(1, color='gray', ls=':'); ax[0].axhline(0.1, color='gray', ls=':')
ax[0].set_xlabel(r'$\kappa_c\eta$'); ax[0].set_ylabel(r'$\nu_T/\nu$'); ax[0].legend(fontsize=7.5, loc='lower left')
ax[1].semilogx(keta[sel], Pi[sel]/eps, 'k', label=r'SGS share $\Pi(\kappa_c)/\varepsilon$'); ax[1].semilogx(keta[sel], resd[sel]/eps, 'r--', label=r'resolved share $\varepsilon_{\rm res}/\varepsilon$')
ax[1].set_xlabel(r'$\kappa_c\eta$'); ax[1].set_ylabel('fraction of the dissipation'); ax[1].legend(fontsize=8, loc='center left')
fig.tight_layout(); save(fig, 'ch14_more2_visc')
for q in (0.05, 0.1, 0.2, 0.3, 0.5, 1.0): i = np.argmin(np.abs(keta-q)); print('kc eta', q, 'nuT/nu %.2f' % r[i], 'Pi/eps %.3f' % (Pi[i]/eps), 'Lilly asympt %.2f' % (0.4444*q**(-4/3)))
