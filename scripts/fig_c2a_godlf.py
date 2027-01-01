"""c2a: Godunov versus Lax-Friedrichs for Burgers' equation (ch15_c2_godlf)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
fl = lambda u: 0.5*u*u
def Fgod(a, b):
    out = np.where(a <= b, np.where(a >= 0, fl(a), np.where(b <= 0, fl(b), 0.0)), np.where((a+b) > 0, fl(a), fl(b))); return out
def run(ul, ur, T, N, F, cfl=0.8):
    dx = 1.0/N; x = (np.arange(N)+0.5)*dx; u = np.where(x < 0.3, ul, ur); t = 0.0
    while t < T-1e-12:
        dt = min(cfl*dx/max(abs(u).max(), 1e-12), T-t); lam = dt/dx
        up = np.concatenate([[u[0]], u, [u[-1]]]); a, b = up[:-1], up[1:]
        Fl = F(a, b, lam); u = u-lam*(Fl[1:]-Fl[:-1]); t += dt
    return x, u
Flf = lambda a, b, lam: 0.5*(fl(a)+fl(b))-(1/(2*lam))*(b-a)
Fg = lambda a, b, lam: Fgod(a, b)
def exact(x, ul, ur, t, x0=0.3):
    if ul > ur: return np.where(x-x0 < 0.5*(ul+ur)*t, ul, ur)
    s = (x-x0)/t; return np.where(s <= ul, ul, np.where(s >= ur, ur, s))
fig, axs = plt.subplots(1, 2, figsize=(7.0, 3.1))
res = {}
for ax, (ul, ur, T, ttl) in zip(axs, [(1.0, 0.0, 0.4, 'shock'), (-1.0, 1.0, 0.25, 'transonic rarefaction')]):
    N = 50; xx = np.linspace(0, 1, 2000)
    ax.plot(xx, exact(xx, ul, ur, T), 'k-', label='exact')
    for F, lab, c, ls in [(Fg, 'Godunov', 'r', '--'), (Flf, 'Lax--Friedrichs', 'b', '-.')]:
        x, u = run(ul, ur, T, N, F); ax.plot(x, u, color=c, ls=ls, marker='o', ms=2.5, label=lab); res[(ttl, lab)] = u
    ax.set_xlabel('$x$'); ax.set_ylabel('$u$'); ax.set_xlim(0, 1)
axs[0].legend(loc='upper right', fontsize=8)
for ttl in ['shock', 'transonic rarefaction']:
    ug, ul_ = res[(ttl, 'Godunov')], res[(ttl, 'Lax--Friedrichs')]
    x = (np.arange(50)+0.5)/50
    if ttl == 'shock':
        w = lambda u: ((u > 0.1) & (u < 0.9)).sum(); print('shock cells between 0.1 and 0.9: god', w(ug), 'LF', w(ul_))
    ex = exact(x, -1.0, 1.0, 0.25) if ttl != 'shock' else exact(x, 1., 0., 0.4)
    print(ttl, 'L1 error god', np.abs(ug-ex).mean(), 'LF', np.abs(ul_-ex).mean())
fs.save(fig, 'ch15_c2_godlf', source_data=['computed by this script'], params=dict(N=50, cfl=0.8, shock='ul=1,ur=0,t=0.4', rar='ul=-1,ur=1,t=0.25', x0=0.3))
