"""Modified wavenumbers of first-derivative schemes and points per wavelength for a given relative error."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, matplotlib.pyplot as plt
from scipy.optimize import brentq
S = {'2nd-order central': lambda t: np.sin(t), '4th-order central': lambda t: (8*np.sin(t)-np.sin(2*t))/6,
     '6th-order central': lambda t: (45*np.sin(t)-9*np.sin(2*t)+np.sin(3*t))/30, '4th-order compact (Pade)': lambda t: 1.5*np.sin(t)/(1+0.5*np.cos(t)), 'spectral': lambda t: t}
fig, ax = plt.subplots(1, 2, figsize=(8.6, 3.4)); t = np.linspace(1e-3, np.pi, 400)
for (n, f), c, ls in zip(S.items(), 'krbcm', fs.LS): ax[0].plot(t/np.pi, f(t)/np.pi, c, ls=ls, label=n)
ax[0].plot([0, 1], [0, 1], 'g:', lw=0.8); ax[0].set_xlabel(r'$k\Delta/\pi$'); ax[0].set_ylabel(r"$k^\prime\Delta/\pi$"); ax[0].legend(loc='upper left', fontsize=7)
tabl = {}
for tol in [0.01, 0.001]:
    for n, f in S.items():
        if n == 'spectral': tabl[(n, tol)] = (np.pi, 2.0); continue
        g = lambda tt: f(tt)/tt-1+tol if f(1e-3)/1e-3 > 0 else 0
        tm = brentq(lambda tt: abs(f(tt)/tt-1)-tol, 0.05, 2.5); tabl[(n, tol)] = (tm, 2*np.pi/tm)
for n in S: print('%-26s tol1%%: k*D=%.3f PPW=%.2f | tol0.1%%: k*D=%.3f PPW=%.2f' % (n, *tabl[(n, .01)], *tabl[(n, .001)]))
tols = np.logspace(-4, -1, 40)
for (n, f), c, ls in zip(list(S.items())[:4], 'krbc', fs.LS):
    pp = [2*np.pi/brentq(lambda tt: abs(f(tt)/tt-1)-tl, 0.01, 2.6) for tl in tols]; ax[1].loglog(tols, pp, c, ls=ls, label=n)
ax[1].axhline(2, color='g', ls=':'); ax[1].set_xlabel(r'relative error of $k^\prime$'); ax[1].set_ylabel('points per wavelength required'); ax[1].legend(loc='upper right', fontsize=7)
fig.tight_layout(); fs.save(fig, 'ch32_more4_modwave', source_data=['analytic'], params=dict())
# 1-D advection test: wave packet over 10 domain lengths... group-velocity error of 2nd-order central at k*D=pi/2
for n in ['2nd-order central', '4th-order central']:
    f = S[n]; kd = np.pi/2; h = 1e-5; cg = (f(kd+h)-f(kd-h))/(2*h); print(n, 'k*D=pi/2 (4 ppw): phase speed ratio %.3f  group speed ratio %.3f' % (f(kd)/kd, cg))
