"""nb9: Falkner-Skan profiles, local similarity on a circular cylinder, entropy of the profile shape (ch26/ch23)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
from scipy.integrate import solve_bvp, trapezoid
from scipy.optimize import brentq
Linf = 22.
def fsol(beta, guess=None):
    eta = np.linspace(0, Linf, 1200)
    y0 = np.vstack([eta-1+np.exp(-eta), 1-np.exp(-eta), np.exp(-eta)]) if guess is None else guess.sol(eta)
    rhs = lambda e, y: np.vstack([y[1], y[2], -y[0]*y[2]-beta*(1-y[1]**2)])
    bc = lambda a, b: np.array([a[0], a[1], b[1]-1])
    s = solve_bvp(rhs, bc, eta, y0, tol=1e-9, max_nodes=100000); return s
def shape(s):
    e = np.linspace(0, Linf, 40001); y = s.sol(e); fp = y[1]
    ds = trapezoid(1-fp, e); th = trapezoid(fp*(1-fp), e); return e, fp, ds, th, y[2][0]
betas = [1.0, 0.5, 0.0, -0.1, -0.15, -0.19]
sols = {}; g = None
for b in [1.0, 0.8, 0.5, 0.3, 0.1, 0.0, -0.05, -0.1, -0.15, -0.18, -0.19, -0.1988]:
    g = fsol(b, g if b < 1 else None) if b != 1.0 else fsol(1.0); sols[b] = g
tab = {}
for b, s in sols.items():
    e, fp, ds, th, fpp = shape(s); p = (1-fp)/ds; p = np.maximum(p, 1e-300); xi = e/ds
    h = -trapezoid(p*np.log(p)*(p > 1e-14), xi)*1  # differential entropy in xi=eta/delta* units (nats)
    tab[b] = (fpp, ds, th, ds/th, h); print('beta=%.4f f\'\'(0)=%.4f delta*=%.4f theta=%.4f H=%.3f h=%.4f nats' % ((b,)+tab[b]))
# separation beta: f''(0)=0
bs = brentq(lambda b: fsol(b, sols[-0.15]).sol(0)[2] if False else fsol(b, sols[-0.15]).y[2][0], -0.1988, -0.15, xtol=1e-7) if False else None
import scipy.optimize as so
bsep = so.brentq(lambda b: fsol(b, sols[-0.18]).y[2][0], -0.2, -0.18, xtol=1e-8); msep = bsep/(2-bsep)
print('beta_sep=', bsep, 'm_sep=', msep)
phi = np.linspace(1e-3, 1.95, 2000); m_loc = phi/np.tan(phi); b_loc = 2*m_loc/(m_loc+1)
phis = brentq(lambda p: p/np.tan(p)-msep, 1.5, 2.2); print('local-similarity separation angle (deg)', np.degrees(phis))
fig, ax = plt.subplots(1, 3, figsize=(11, 3.2))
for b, col, ls in zip(betas, ['k', 'r', 'b', 'c', 'm', 'g'], ['-', '--', '-.', ':', (0, (5, 1, 1, 1, 1, 1)), (0, (1, 1))]):
    bb = min(sols, key=lambda q: abs(q-b)); e, fp, ds, th, _ = shape(sols[bb]); ax[0].plot(e/ds, fp, color=col, ls=ls, label='$\\beta=%.2f$' % bb)
ax[0].set_xlim(0, 5); ax[0].set_xlabel('$y/\\delta^*$'); ax[0].set_ylabel('$u/U_e$'); ax[0].legend(loc='lower right'); ax[0].text(0.03, 0.92, '(a)', transform=ax[0].transAxes)
ax[1].plot(np.degrees(phi), b_loc, 'k-'); ax[1].axhline(bsep, color='r', ls='--'); ax[1].axvline(np.degrees(phis), color='r', ls=':')
ax[1].set_xlim(0, 115); ax[1].set_ylim(-0.6, 1.2); ax[1].set_xlabel('angle $\\varphi$ from front stagnation point (deg)'); ax[1].set_ylabel('local $\\beta(\\varphi)=2m/(m+1)$'); ax[1].text(0.03, 0.08, '(b)', transform=ax[1].transAxes)
bb = np.array(sorted(tab)); ax[2].plot(bb, [tab[b][3] for b in bb], 'k-o', ms=3, label='shape factor $H$')
ax2 = ax[2].twinx(); ax2.plot(bb, [tab[b][4] for b in bb], 'r--s', ms=3); ax2.set_ylabel('$h$ of $p(y/\\delta^*)$ (nat)', color='r')
ax[2].set_xlabel('$\\beta$'); ax[2].set_ylabel('$H=\\delta^*/\\theta$'); ax[2].text(0.03, 0.92, '(c)', transform=ax[2].transAxes)
fig.tight_layout(); fs.save(fig, 'ch26_note_fsprof', params=dict(Linf=Linf, betas=betas, bsep=bsep))
