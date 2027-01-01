"""Error in u_tau from a wall-position error eps: linear-sublayer fit vs log-law (Clauser) fit, Spalding profile (kappa=0.41, B=5.0), nu=1.5e-5, u_tau=0.5 m/s."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, matplotlib.pyplot as plt
from scipy.optimize import brentq, least_squares
kap, Bc, nu, ut = 0.41, 5.0, 1.5e-5, 0.5; lv = nu/ut
def yp(U): ku = kap*U; return U + np.exp(-kap*Bc)*(np.exp(ku)-1-ku-ku**2/2-ku**3/6)
def Uplus(y): return np.array([brentq(lambda u: yp(u)-v, 0, 40) for v in np.atleast_1d(y)])
def est(eps_plus):
    # probe positions measured from a wrong wall origin: y_meas = y_true + eps
    ys = np.linspace(1, 5, 5)*1.0; Us = ut*Uplus(ys); ym = (ys+eps_plus)*lv
    uA = np.sqrt(np.sum(Us*ym)/np.sum(ym**2)*nu*1.0)  # least-squares U = u_tau^2 y/nu through origin
    yl = np.logspace(np.log10(40), np.log10(200), 12); Ul = ut*Uplus(yl); yml = (yl+eps_plus)*lv
    f = lambda p: Ul/p[0] - (np.log(yml*p[0]/nu)/kap + 5.0)
    uB = least_squares(f, [0.4]).x[0]
    return uA, uB
fig, ax = plt.subplots(figsize=(5.2, 3.3)); e = np.linspace(-3, 3, 61); A = []; B = []
for x in e: a, b = est(x); A.append(a/ut-1); B.append(b/ut-1)
ax.plot(e, 100*np.array(A), 'k', label=r'sublayer fit, $y^+\in[1,5]$'); ax.plot(e, 100*np.array(B), 'r--', label=r'log-law fit, $y^+\in[40,200]$')
ax.axhline(0, color='b', ls=':'); ax.set_xlabel(r'wall-position error $\epsilon^+=\epsilon u_\tau/\nu$'); ax.set_ylabel(r'error in $u_\tau$ (\%)'); ax.legend(loc='upper right')
fig.tight_layout(); fs.save(fig, 'ch30_more4_wallpos', source_data=['analytic Spalding'], params=dict(nu=nu, u_tau=ut))
print('viscous length um', lv*1e6)
for x in [-1, -0.5, 0.5, 1, 3]: a, b = est(x); print('eps+=%.1f (%.0f um): sublayer %.1f%%  log %.2f%%' % (x, x*lv*1e6, 100*(a/ut-1), 100*(b/ut-1)))
