"""Passive scalar: Batchelor / Obukhov-Corrsin scales vs Schmidt number and the asymptotic spectrum ranges (ch13 more2)."""
from figstyle import *
Sc = np.logspace(-2, 3, 200)
eta = 1.0
etaB = eta*Sc**-0.5            # Sc>1
etaOC = eta*Sc**-0.75          # Sc<1 : (D^3/eps)^{1/4}
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
sm = np.where(Sc >= 1, etaB, etaOC)
ax[0].loglog(Sc, sm/eta, 'k', label=r'smallest scalar scale$/\eta$')
ax[0].loglog(Sc[Sc >= 1], etaB[Sc >= 1], 'r--', lw=0.8, label=r'$\mathrm{Sc}^{-1/2}$ (Batchelor)')
ax[0].loglog(Sc[Sc <= 1], etaOC[Sc <= 1], 'b-.', lw=0.8, label=r'$\mathrm{Sc}^{-3/4}$ (Obukhov--Corrsin)')
ax[0].set_xlabel(r'Schmidt (or Prandtl) number $\mathrm{Sc}=\nu/D$'); ax[0].set_ylabel(r'scale ratio'); ax[0].legend(fontsize=8)
# spectra (asymptotes joined smoothly) for Sc=1, 7, 700 : k in units of 1/eta; E_theta ~ chi*eps^-1/3 k^-5/3 (OC) ; chi*(nu/eps)^{1/2} k^-1 (Batchelor)
k = np.logspace(-3, 3, 2000); a = 1.0
for Sck, c, ls in [(1, 'k', '-'), (7, 'r', '--'), (700, 'b', '-.')]:
    kB = Sck**0.5   # in 1/eta
    E = np.where(k < 1, k**(-5/3), k**(-1.0))*np.exp(-(k/kB)**2*0.5)   # joined at k eta=1 (continuous), Gaussian-like cutoff at Batchelor wavenumber
    ax[1].loglog(k, E, c, ls=ls, label=r'$\mathrm{Sc}=%d$' % Sck)
ax[1].set_xlim(1e-2, 1e3); ax[1].set_ylim(1e-7, 1e4)
ax[1].set_xlabel(r'$\kappa\eta$'); ax[1].set_ylabel(r'$E_\theta$ (arb. units)'); ax[1].legend(fontsize=8, loc='lower left')
fig.tight_layout(); save(fig, 'ch13_more2_scalar')
for s in (0.71, 7, 700): print(s, 'etaB/eta', s**-0.5, 'N ratio', max(1, s**0.5), 'pts ratio', max(1, s**1.5))
