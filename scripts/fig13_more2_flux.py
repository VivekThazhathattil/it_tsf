"""Constant-flux argument: flux Pi ~ k^{5/2}E^{3/2} for spectra of different slope, and cumulative cascade time (ch13 more2)."""
from figstyle import *
x = np.logspace(0, 4, 400)   # kappa/kappa_0 ; kappa_0 L ~ 1
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
for s, c, ls in [(1.4, 'b', '-.'), (5/3, 'k', '-'), (2.0, 'r', '--')]:
    E = x**(-s); Pi = x**2.5*E**1.5; ax[0].loglog(x, Pi, c, ls=ls, label=r'$E\propto\kappa^{-%.2f}$' % s if abs(s-5/3) > 1e-6 else r'$E\propto\kappa^{-5/3}$')
ax[0].set_xlabel(r'$\kappa/\kappa_0$'); ax[0].set_ylabel(r'$\Pi(\kappa)/\Pi(\kappa_0)=\kappa^{5/2}E^{3/2}/(\ldots)_0$'); ax[0].legend(fontsize=8)
# cumulative transit time in units of tau_0 for K41: int tau dln k = 1.5(1-x^{-2/3})
tau = x**(-2/3); T = 1.5*(1-x**(-2/3))
ax[1].semilogx(x, tau, 'k', label=r'$\tau(\kappa)/\tau_0=(\kappa/\kappa_0)^{-2/3}$')
ax[1].semilogx(x, T, 'r--', label=r'cumulative $\int\tau\,\mathrm{d}\ln\kappa\,/\tau_0$')
ax[1].axhline(1.5, color='b', ls=':', label='limit $3/2$')
ax[1].set_xlabel(r'$\kappa/\kappa_0$'); ax[1].set_ylabel(r'time in units of $\tau_0$'); ax[1].legend(fontsize=8, loc='center right'); ax[1].set_ylim(0, 1.8)
fig.tight_layout(); save(fig, 'ch13_more2_flux')
for s in (1.4, 5/3, 2.0): print(s, 'Pi(1e4)/Pi(1)=', (1e4)**(2.5-1.5*s))
