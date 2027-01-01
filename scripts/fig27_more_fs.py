"""Ch27 more: Falkner-Skan boundary layers: pressure gradient creates an inflection point; profiles, curvature and shape factor."""
from figstyle import *
from scipy.integrate import solve_bvp
def fs(beta, eta_max=14, guess=None):
    def rhs(e, y): return np.vstack([y[1], y[2], -y[0]*y[2]-beta*(1-y[1]**2)])
    bc = lambda a, b: np.array([a[0], a[1], b[1]-1]); e = np.linspace(0, eta_max, 400)
    y0 = np.vstack([e-1+np.exp(-e), 1-np.exp(-e), np.exp(-e)]) if guess is None else guess
    s = solve_bvp(rhs, bc, e, y0, tol=1e-9, max_nodes=20000); return s
cases = [(-0.18, '-', 'k'), (0.0, '--', 'r'), (0.3, '-.', 'b'), (1.0, ':', 'c')]; e = np.linspace(0, 8, 400)
fig, ax = plt.subplots(1, 3, figsize=(8.2, 3.0))
for beta, ls, c in cases:
    s = fs(beta); f1, f2 = s.sol(e)[1], s.sol(e)[2]; f3 = -s.sol(e)[0]*f2-beta*(1-f1**2)
    eta = np.linspace(0, 14, 5000); u = s.sol(eta)[1]; ds = np.trapezoid(1-u, eta); th = np.trapezoid(u*(1-u), eta)
    print(beta, 'f2(0)', s.sol(0)[2], 'H', ds/th, 'ds', ds)
    ax[0].plot(f1, e, ls, color=c, label=fr'$\beta={beta}$, $H={ds/th:.2f}$'); ax[1].plot(f3, e, ls, color=c)
    ax[2].plot(e, f2*0+f2, ls, color=c)
ax[0].set_xlabel(r'$U/U_e=f^\prime(\eta)$'); ax[0].set_ylabel(r'similarity coordinate $\eta$'); ax[0].legend(fontsize=6.5, loc='upper left'); ax[0].set_ylim(0, 8)
ax[1].axvline(0, color='gray', lw=0.6); ax[1].set_xlabel(r'$f^{\prime\prime\prime}\propto U^{\prime\prime}$'); ax[1].set_ylabel(r'$\eta$'); ax[1].set_ylim(0, 8)
ax[2].set_xlabel(r'$\eta$'); ax[2].set_ylabel(r'$f^{\prime\prime}\propto U^\prime$ (vorticity)'); ax[2].axhline(0, color='gray', lw=0.6)
fig.tight_layout(); save(fig, 'ch27_more_fs', params=dict(betas=[c[0] for c in cases]))
