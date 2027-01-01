"""wk3 item 31: toy blow-off model: adiabatic well-stirred reactor (recirculation zone) with periodically modulated residence time."""
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
q, Ta = 5.0, 60.0            # T_b/T_u=6, activation temperature 10*T_b (in T_u units)
A = 1.0/np.exp(-Ta/(1 + q))  # chemical time at burnt temperature = 1
Tf = lambda Y: 1 + q*(1 - Y)
def rhs(t, y, tau0, eps, f):
    Y = y[0]; tau = tau0/(1 + eps*np.sin(2*np.pi*f*t)); return [(1 - Y)/tau - A*Y*np.exp(-Ta/Tf(Y))]
# steady critical residence time: fold of the S-curve
def Ysteady(tau):  # burning branch, solve (1-Y)/tau = A Y exp(-Ta/T) for the lowest Y by bracketing from small Y
    g = lambda Y: (1 - Y)/tau - A*Y*np.exp(-Ta/Tf(Y)); Ys = np.linspace(1e-9, 1 - 1e-9, 20001); v = g(Ys); i = np.where(np.sign(v[:-1]) != np.sign(v[1:]))[0]
    return [brentq(g, Ys[j], Ys[j+1]) for j in i]
lo, hi = 0.05, 50.0
for _ in range(60):
    m = np.sqrt(lo*hi); (lo, hi) = (lo, m) if len(Ysteady(m)) >= 1 else (m, hi)
tau_c = hi; print('steady critical residence time tau_c', tau_c, 'roots', Ysteady(tau_c*1.01), Ysteady(tau_c*0.99))
def survives(tau0, eps, f, ncyc=60):
    r0 = Ysteady(max(tau0, 1.02*tau_c)); Y0 = r0[0]; T = max(ncyc/f, 400.) if f > 0 else 400.
    s = solve_ivp(rhs, [0, T], [Y0], args=(tau0, eps, f), method='LSODA', rtol=1e-8, atol=1e-10, max_step=0.1/max(f, 1e-3)/4)
    return s.y[0, -1] < 0.5
def tau_crit(eps, f):  # smallest mean residence time (largest mean velocity) that survives
    lo, hi = 0.3*tau_c, 3*tau_c
    for _ in range(18):
        m = 0.5*(lo + hi); (lo, hi) = (lo, m) if survives(m, eps, f) else (m, hi)
    return hi
fs_ = np.logspace(-1.5, 1.0, 9)/tau_c; epss = [0.2, 0.4, 0.6]; res = {}
fig, ax = plt.subplots(figsize=(4.8, 3.3))
for e, c, ls in zip(epss, ['k', 'r', 'b'], ['-', '--', '-.']):
    r = [tau_c/tau_crit(e, f) for f in fs_]; res[e] = r   # U_bo(e,f)/U_bo(0) = tau_c0 / tau_c(e,f)
    ax.semilogx(fs_*tau_c, r, color=c, ls=ls, marker='o', ms=3, label=r'$\epsilon=%.1f$' % e)
    ax.axhline(1/(1 + e), color=c, lw=0.6, ls=':')
ax.axhline(1, color='c', ls=':'); ax.set_xlabel(r'$f\,\tau_c$'); ax.set_ylabel(r'$U_{bo}(\epsilon,f)/U_{bo}(0)$'); ax.legend(fontsize=8, loc='lower right'); ax.set_ylim(0.5, 1.05)
fig.tight_layout(); fs.save(fig, 'ch28_wk_blowoff', params=dict(q=q, Ta=Ta, tau_c=tau_c))
print('f tau_c', np.round(fs_*tau_c, 3)); 
for e in epss: print('eps', e, 'ratio', np.round(res[e], 3), 'quasi-steady 1/(1+eps)=', round(1/(1 + e), 3))
