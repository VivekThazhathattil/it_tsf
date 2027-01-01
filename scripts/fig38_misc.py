"""Figures for chapter 38 (maths, physics, engineering odds and ends)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Polygon, Circle
import figstyle as fs
# 1 limits of the form 1^infinity
x = np.logspace(-4, 0, 300)
fig, ax = plt.subplots(); ax.semilogx(x, (1 + x) ** (1 / x), 'k-', label='$(1+x)^{1/x}\\to e$')
ax.semilogx(x, (1 + x) ** (2 / x), 'r--', label='$(1+x)^{2/x}\\to e^2$'); ax.semilogx(x, (1 + x ** 2) ** (1 / x), 'b-.', label='$(1+x^2)^{1/x}\\to1$')
ax.semilogx(x, (1 + np.sqrt(x)) ** (1 / x), 'c:', label='$(1+\\sqrt{x})^{1/x}\\to\\infty$'); ax.set_ylim(0, 12); ax.set_xlabel('$x$ (the base is $1+$ something that tends to $0$ with $x$)'); ax.set_ylabel('value of the expression'); ax.legend(loc='upper right', fontsize=8)
for n in (1, 10, 100, 1e6): print('n', n, (1 + 1 / n) ** n)
print('sqrt: x=1e-4', (1 + 1e-2) ** 1e4, ' x=1e-2', (1 + .1) ** 100)
fs.save(fig, 'ch38_limit', params={'x': 'log 1e-4..1'})
# 2 Minkowski diagram
v = 0.6; g = 1 / np.sqrt(1 - v ** 2); print('gamma(0.6)=', g)
fig, ax = plt.subplots(figsize=(4.6, 4.6)); s = np.linspace(-3, 3, 5)
ax.plot(s, s, 'g:', s, -s, 'g:'); ax.plot([-3, 3], [0, 0], 'k-', lw=0.8); ax.plot([0, 0], [-0.2, 3.2], 'k-', lw=0.8)
ax.plot([-3 * v, 3 * v], [-3, 3], 'r-', lw=1.0); ax.plot([-3, 3], [-3 * v, 3 * v], 'r--', lw=1.0)
th = np.linspace(-1.2, 1.2, 200); ax.plot(2 * np.sinh(th), 2 * np.cosh(th), 'b-', lw=1.0)
ax.plot(2 * np.sinh(.6931), 2 * np.cosh(.6931), 'bo'); eta = np.arctanh(v)
ax.plot([0, 2 * np.sinh(eta)], [0, 2 * np.cosh(eta)], 'b-', lw=1.8)
ax.plot([0, 0], [0, 2], 'k-', lw=1.8)
ax.text(2.55, -0.25, '$x$', fontsize=11); ax.text(0.1, 3.1, '$ct$', fontsize=11); ax.text(1.95, 3.05, "$ct'$", color='r'); ax.text(2.55, 1.4, "$x'$", color='r'); ax.text(-2.9, 2.7, 'light', color='g', fontsize=8)
ax.text(0.12, 0.9, '$\\tau=2$', fontsize=9); ax.text(1.65, 2.05, f'$\\gamma\\tau={2*g:.2f}$', color='b', fontsize=9)
ax.set_xlim(-3, 3); ax.set_ylim(-1.5, 3.3); ax.set_aspect('equal'); ax.set_xlabel('$x$'); ax.set_ylabel('$ct$')
fs.save(fig, 'ch38_minkowski', params={'v/c': v})
# 3 AC vs DC: transmission loss
P = 100e6; R = 0.03 * 100; V = np.array([11e3, 33e3, 110e3, 220e3, 400e3, 765e3]); I = P / V; loss = I ** 2 * R
for a, b, c in zip(V, I, loss): print('V', a / 1e3, 'kV I', b, 'A loss', c / 1e6, 'MW', 100 * c / P, '%')
Vc = np.logspace(4.7, 6, 100); fig, ax = plt.subplots(); ax.loglog(Vc / 1e3, 100 * (P / Vc) ** 2 * R / P, 'k-', label='$P_{loss}/P=PR/V^2$')
ax.axhline(100, color='r', ls='--', label='loss $=$ delivered power'); ax.loglog(V / 1e3, 100 * loss / P, 'ko'); ax.set_xlabel('line voltage $V$ (kV)'); ax.set_ylabel('resistive loss (\\% of $P$)'); ax.legend(loc='lower left'); ax.set_ylim(1e-2, 1e4)
fs.save(fig, 'ch38_acdc', params={'P_W': P, 'R_ohm': R})
# 4 Planck
h, c, k = 6.62607015e-34, 2.99792458e8, 1.380649e-23
def B(l, T): return 2 * h * c ** 2 / l ** 5 / np.expm1(h * c / (l * k * T))
lam = np.linspace(100e-9, 4000e-9, 4000); lv = np.linspace(400e-9, 700e-9, 600)
fig, ax = plt.subplots(); ax.axvspan(400, 700, color='0.9')
for T, cl, ls in ((1000, 'k', '-'), (2000, 'r', '--'), (2800, 'b', '-.'), (5772, 'm', ':')):
    ax.plot(lam * 1e9, B(lam, T) * lam / (1) * np.pi / (5.670374419e-8 * T ** 4), cl, ls=ls, label=f'$T={T}$ K')
    la = np.linspace(50e-9, 200e-6, 400000); fr = np.trapezoid(B(lv, T), lv) / np.trapezoid(B(la, T), la); print('T', T, 'visible fraction', fr, 'peak nm', 2.897771955e-3 / T * 1e9)
ax.set_xlabel('wavelength (nm)'); ax.set_ylabel('fraction of power per $\\ln\\lambda$'); ax.legend(loc='upper right'); ax.set_xlim(100, 4000); ax.set_ylim(0, 0.95)
fs.save(fig, 'ch38_planck', params={'T': [1000, 2000, 2800, 5772]})
# 5 fillet / chamfer
fig, axs = plt.subplots(1, 3, figsize=(6.6, 2.4)); r = 1.0
for a, (nm, kind) in zip(axs, (('sharp corner', 0), ('chamfer $d=1$', 1), ('fillet $r=1$', 2))):
    if kind == 0: pts = [(0, 0), (3, 0), (3, 3), (0, 3)]
    elif kind == 1: pts = [(0, 0), (3 - 1, 0), (3, 1), (3, 3), (0, 3)]
    else:
        t = np.linspace(-np.pi / 2, 0, 30); pts = [(0, 0), (3 - r, 0)] + [(3 - r + r * np.cos(u), r + r * np.sin(u)) for u in t] + [(3, 3), (0, 3)]
    a.add_patch(Polygon(pts, fc='0.85', ec='k')); a.set_xlim(-.3, 3.3); a.set_ylim(-.3, 3.3); a.set_aspect('equal'); a.set_xlabel(nm); a.set_xticks([]); a.set_yticks([])
print('removed area chamfer d=1:', 0.5, ' fillet r=1:', 1 - np.pi / 4)
fs.save(fig, 'ch38_fillet', params={'schematic': True})
# 6 overset
fig, ax = plt.subplots(figsize=(5.2, 4.2)); xb = np.arange(-3, 3.01, 0.5); X, Y = np.meshgrid(xb, xb)
rc = 1.0; ro = 2.0; rr, tt = np.meshgrid(np.linspace(rc, ro, 5), np.linspace(0, 2 * np.pi, 41)); Xc, Yc = rr * np.cos(tt), rr * np.sin(tt)
d = np.hypot(X, Y); hole = d < rc + 0.05; fringe = (d >= rc + 0.05) & (d < rc + 0.55); outside = d >= 2.6
ax.plot(X, Y, 'k-', lw=0.3); ax.plot(X.T, Y.T, 'k-', lw=0.3)
ax.plot(Xc, Yc, 'r-', lw=0.4); ax.plot(Xc.T, Yc.T, 'r-', lw=0.4)
ax.plot(X[hole & (d > 0)], Y[hole & (d > 0)], 'kx', ms=4, label='blanked'); ax.plot(X[0:1, 0:0], Y[0:1, 0:0])
ax.plot(X[fringe], Y[fringe], 'bs', ms=4, mfc='none', label='fringe (from body grid)')
f2 = tt == tt; ax.plot(Xc[:, -1], Yc[:, -1], 'mo', ms=4, mfc='none', label='outer edge (from background)')
ax.add_patch(Circle((0, 0), rc, fc='0.8', ec='k')); ax.set_aspect('equal'); ax.set_xlim(-3, 3); ax.set_ylim(-3, 4.8); ax.set_xlabel('$x$'); ax.set_ylabel('$y$'); ax.legend(loc='upper center', fontsize=7)
fs.save(fig, 'ch38_overset', params={'schematic': True})
# 7 cost scaling with smallest feature
L = 1.0; h = np.logspace(-3, -1, 50); N = (L / h) ** 3; cost = N * (L / h)
fig, ax = plt.subplots(); ax.loglog(h * 1e3, N, 'k-', label='number of cells $N=(L/h)^3$'); ax.loglog(h * 1e3, cost, 'r--', label='cells $\\times$ time steps $\\propto h^{-4}$')
ax.set_xlabel('smallest cell size $h$ (mm), $L=1$ m'); ax.set_ylabel('count (arbitrary units for cost)'); ax.legend(loc='upper right')
print('h=10mm N', (L / 0.01) ** 3, 'h=1mm N', (L / 0.001) ** 3, 'cost ratio', (10) ** 4)
fs.save(fig, 'ch38_cost', params={'L': L})
