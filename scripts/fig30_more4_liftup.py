"""Lift-up in wall units: u_t = -S v - K^2 u, v_t = -K^2 v (nu=1 in wall units), integrated by RK4 and compared with the closed form."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
S, v0 = 0.25, 0.1   # illustrative shear dU+/dy+ and initial v+
def run(lam):
    K2 = (2*np.pi/lam)**2
    sol = solve_ivp(lambda t, q: [-S*q[1]-K2*q[0], -K2*q[1]], [0, 1500], [0, v0], rtol=1e-10, atol=1e-12, dense_output=True)
    return K2, sol
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.3)); t = np.linspace(0, 1000, 500)
for lam, c, ls in zip([50, 100, 200], 'krb', fs.LS):
    K2, sol = run(lam); u = -sol.sol(t)[0]; ex = S*v0*t*np.exp(-K2*t)
    ax[0].plot(t, u, c, ls=ls, label=r'$\lambda_z^+=%d$' % lam); ax[0].plot(t[::40], ex[::40], c+'o', ms=3)
    um = S*v0/(np.e*K2); print(lam, 'tmax=%.0f umax(formula)=%.3f numeric=%.3f  amplification=%.1f' % (1/K2, um, u.max(), um/v0))
ax[0].set_xlabel(r'$t^+$'); ax[0].set_ylabel(r'$-u^{\prime+}$ (streak amplitude)'); ax[0].legend(loc='center right')
lam = np.linspace(20, 600, 200); K2 = (2*np.pi/lam)**2
ax[1].plot(lam, S/(np.e*K2), 'k'); ax[1].set_xlabel(r'$\lambda_z^+$'); ax[1].set_ylabel(r'$|u|_{\max}/v_0=S/(\mathrm{e}K^2)$')
fig.tight_layout(); fs.save(fig, 'ch30_more4_liftup', source_data=['analytic + RK integration'], params=dict(S=S, v0=v0))
