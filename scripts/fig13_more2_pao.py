"""Lin-equation flux Pi(k) and Pao closed-form spectrum vs model spectrum (ch13 more2)."""
from figstyle import *
from scipy.integrate import cumulative_trapezoid as cumtr
C = 1.5; nu = 1.0; eps = 1.0; eta = (nu**3/eps)**0.25
k = np.logspace(-4, 0.7, 4000)/eta; ke = k*eta
Epao = C*eps**(2/3)*k**(-5/3)*np.exp(-1.5*C*ke**(4/3)); Pi = eps*np.exp(-1.5*C*ke**(4/3))
D = 2*nu*k**2*Epao; cumD = cumtr(D, k, initial=0)
def pope(k, L, eta, C=1.5, p0=2, cL=6.78, beta=5.2, ce=0.40):
    fL = (k*L/np.sqrt((k*L)**2+cL))**(5/3+p0); fe = np.exp(-beta*(((k*eta)**4+ce**4)**0.25-ce)); return C*eps**(2/3)*k**(-5/3)*fL*fe
Ep = pope(k, 1000*eta, eta); Dp = 2*nu*k**2*Ep; cumDp = cumtr(Dp, k, initial=0)
print('int D pao (k eta<5):', cumD[-1], ' pope:', cumDp[-1])
print('Pi/eps at k eta=0.1,0.3,1:', [float(np.exp(-1.5*C*x**(4/3))) for x in (0.1, 0.3, 1.0)])
print('peak k D at k eta=', (1/(1.5*C))**0.75)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
ax[0].semilogx(ke, Pi/eps, 'k', label=r'$\Pi(\kappa)/\varepsilon$ (Pao)')
ax[0].semilogx(ke, cumD/eps, 'r--', label=r'$\int_0^\kappa 2\nu\kappa^2E\,\mathrm{d}\kappa/\varepsilon$ (Pao)')
ax[0].semilogx(ke, 1-cumDp/eps, 'b-.', label=r'$\Pi/\varepsilon$ (model spectrum, $L/\eta=1000$)')
ax[0].set_xlabel(r'$\kappa\eta$'); ax[0].set_ylabel('fraction of $\\varepsilon$'); ax[0].set_xlim(1e-3, 5); ax[0].legend(loc='lower left', fontsize=7.5)
ax[1].loglog(ke, k**(5/3)*Epao/eps**(2/3), 'k', label='Pao (flux closure)')
ax[1].loglog(ke, k**(5/3)*Ep/eps**(2/3), 'b-.', label='model spectrum')
ax[1].axhline(C, color='r', ls='--', label=r'$C=1.5$'); ax[1].set_ylim(1e-4, 5); ax[1].set_xlim(1e-3, 5)
ax[1].set_xlabel(r'$\kappa\eta$'); ax[1].set_ylabel(r'$\kappa^{5/3}E(\kappa)/\varepsilon^{2/3}$'); ax[1].legend(loc='lower left', fontsize=8)
fig.tight_layout(); save(fig, 'ch13_more2_pao', params=dict(C=C))
