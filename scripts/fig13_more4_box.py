"""ch13 more4: effect of the finite periodic box (side 2pi, lowest wavenumber 1) on energy and dissipation for a model spectrum."""
from figstyle import *
from scipy.integrate import trapezoid
from fig13_more4_slope import model
nu_eps = 1.0; Re_eta = 1.0  # eps=1
kap = np.linspace(1e-4, 40, 400001)
Ls = np.array([0.1, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0]); out = []
for L in Ls:
    eta = L/2000.; kk = np.linspace(1e-4, 8/eta, 400001) if False else None
    k = np.concatenate([np.linspace(1e-4, 60, 300000), np.linspace(60, 8/eta, 200000)[1:]]) if 8/eta > 60 else np.linspace(1e-4, 60, 300000)
    E = model(k, L, eta); ke = trapezoid(E, k); miss = trapezoid(E[k < 1], k[k < 1])/ke
    n = np.arange(1, int(8/eta)+1) if 8/eta < 5e6 else None
    # one shell per integer wavenumber: energy in shell n = int_{n-1/2}^{n+1/2} E; first shell contains kappa in (0.5,1.5): box has only kappa>=1
    En = np.array([trapezoid(E[(k >= m-0.5) & (k < m+0.5)], k[(k >= m-0.5) & (k < m+0.5)]) for m in range(1, 61)])
    modes = 4*np.pi*np.arange(1, 61)**2
    out.append((L, ke, miss, En[0]/ke, En[:3].sum()/ke, 2*trapezoid(k**2*E, k)))
    print('L=%.2f (L/box=%.3f): k=%.3f  energy at kappa<1: %.3f ; first shell %.3f ; shells 1-3 %.3f ; sum of shells %.4f' % (L, L/(2*np.pi), ke, miss, En[0]/ke, En[:3].sum()/ke, En.sum()/ke))
    if L == 1.5: Ekeep = (k, E, En)
fig, ax = plt.subplots(1, 2, figsize=(9, 3.3))
for L, c, ls in zip((0.25, 1.0, 3.0), 'rkb', ('--', '-', '-.')):
    eta = L/2000.; k = np.logspace(-2, 0.7, 2000); ax[0].loglog(k, model(k, L, eta)/ (trapezoid(model(np.logspace(-4,4,50000),L,eta),np.logspace(-4,4,50000))), color=c, ls=ls, label='$L=%.2f$ m' % L)
ax[0].axvline(1, color='0.4', lw=0.8); ax[0].set_xlabel(r'$\kappa$ (rad/m)'); ax[0].set_ylabel(r'$E(\kappa)/k$ (m)'); ax[0].legend(loc='upper left')
ax[1].semilogx(np.array([o[0] for o in out])/(2*np.pi), [o[2] for o in out], 'ko-', label=r'energy at $\kappa<1$'); ax[1].semilogx(np.array([o[0] for o in out])/(2*np.pi), [o[3] for o in out], 'rs--', label='first shell $\\kappa\\in[1/2,3/2)$')
ax[1].set_xlabel('$L/(2\\pi)$ with box side $2\\pi$'); ax[1].set_ylabel('fraction of the kinetic energy'); ax[1].legend(loc='upper left')
fig.tight_layout(); save(fig, 'ch13_more4_box', params=dict(L_over_eta=2000))
