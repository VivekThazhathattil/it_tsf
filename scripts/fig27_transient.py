"""Ch27: transient growth G(t), G_max(Re) scaling, optimal perturbations (Couette, Poiseuille), pseudospectra, resolvent norms."""
from figstyle import *
from fig27_lib import *
N = 56
def gmax(Re, al, be, kind, ts):
    lam, V, C = modal(N, Re, al, be, kind); G = growth(lam, C, ts); return G.max(), ts[G.argmax()], G
def best_beta(Re, kind, al=0.0, bes=np.linspace(0.8, 3.0, 12)):
    ts = np.linspace(0.02*Re, 0.2*Re, 24); r = [gmax(Re, al, b, kind, ts)[:2] for b in bes]; i = int(np.argmax([x[0] for x in r])); return bes[i], r[i]
out = {}
ts = np.linspace(0.5, 260, 300); Re0 = 1000
res = {}
for kind in ['couette', 'poiseuille']:
    b, _ = best_beta(Re0, kind)
    from scipy.optimize import minimize_scalar
    rr = minimize_scalar(lambda bb: -gmax(Re0, 0.0, bb, kind, np.linspace(40, 140, 21))[0], bounds=(b-0.3, b+0.3), method='bounded', options=dict(xatol=1e-3)); b = rr.x
    g, tm, G = gmax(Re0, 0.0, b, kind, ts); res[kind] = (b, g, tm, G); print(kind, 'beta', b, 'Gmax', g, 'tmax', tm)
# 2D Orr (beta=0) at Re=1000
orr = {}
for kind in ['couette', 'poiseuille']:
    best = (0, 0, 0, None)
    for a in [0.3, 0.6, 1.0, 1.5, 2.0] if kind == 'couette' else [0.5, 1.0, 1.5, 2.0]:
        g, tm, G = gmax(Re0, a, 0.0, kind, ts)
        if g > best[1]: best = (a, g, tm, G)
    orr[kind] = best; print('Orr', kind, best[:3])
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
for (kind, ls, c) in [('couette', '-', 'k'), ('poiseuille', '--', 'r')]:
    ax[0].plot(ts, res[kind][3], ls, color=c, label=f'{kind}, $\\alpha=0$, $\\beta={res[kind][0]:.2f}$ (streaks)')
    ax[0].plot(ts, orr[kind][3], ls, color='b' if kind == 'couette' else 'c', lw=1.0, label=f'{kind}, $\\alpha={orr[kind][0]:g}$, $\\beta=0$ (Orr)')
ax[0].set_yscale('log'); ax[0].set_ylim(1, 3000); ax[0].set_xlabel(r'$t$ (in $h/U_0$)'); ax[0].set_ylabel(r'$G(t)$'); ax[0].legend(fontsize=6.5, loc='upper right')
Rs = np.array([100, 200, 400, 700, 1000, 1500, 2000]); GM = {k: [] for k in ['couette', 'poiseuille']}; TM = {k: [] for k in GM}
for kind in GM:
    for R in Rs:
        tss = np.linspace(0.02*R, 0.25*R, 40); bb = np.linspace(1.0, 2.8, 10); best = max((gmax(R, 0.0, b, kind, tss)[:2] for b in bb), key=lambda z: z[0]); GM[kind].append(best[0]); TM[kind].append(best[1])
for (kind, mk, c) in [('couette', 'o', 'k'), ('poiseuille', 's', 'r')]:
    ax[1].loglog(Rs, GM[kind], mk+'-', color=c, ms=4, label=kind); print(kind, 'G/Re^2', np.array(GM[kind])/Rs**2, 'tmax/Re', np.array(TM[kind])/Rs)
ax[1].loglog(Rs, 1.2e-3*Rs**2, ':', color='gray', label=r'$\propto Re^2$'); ax[1].set_xlabel(r'$Re$'); ax[1].set_ylabel(r'$G_{\max}$'); ax[1].legend()
save(fig, 'ch27_transient', params=dict(N=N, Re=Re0))
np.savez('../notes/ch27_transient.npz', Rs=Rs, **{'G_'+k: GM[k] for k in GM})
