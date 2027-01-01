"""Norms, rotational invariance, anisotropy for rbf2."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
from scipy.stats import qmc
nrm = {'2': lambda d: np.hypot(d[..., 0], d[..., 1]), 'inf': lambda d: np.abs(d).max(-1), '1': lambda d: np.abs(d).sum(-1)}
# rotation invariance
th = np.pi/4; R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]]); x = np.array([1., 0.]); xr = R@x
for k, n in nrm.items(): print("norm", k, "|x|=", n(x), " |Rx|=", n(xr), " Gaussian(eps=1) values", np.exp(-n(x)**2), np.exp(-n(xr)**2))
# kink of exp(-max(x^2,y^2)) across the diagonal: gradient left/right of x=y at (0.5,0.5)
g = lambda p: np.exp(-max(p[0]**2, p[1]**2)); e = 1e-6; p = np.array([0.5, 0.5])
gx = lambda q: (g(q+[e, 0])-g(q-[e, 0]))/(2*e)
print("d/dx of exp(-||x||inf^2) just below diagonal (y=0.5-1e-4):", gx(np.array([0.5, 0.5-1e-4])), " just above:", gx(np.array([0.5, 0.5+1e-4])))
# spectral decay of the kernels on a 2D grid: FT along axis ky=0 and diagonal
M = 512; L = 40.; xs = (np.arange(M)-M//2)*L/M; X, Y = np.meshgrid(xs, xs, indexing='ij'); D = np.stack([X, Y], -1)
fig, ax = plt.subplots(1, 3, figsize=(11.5, 3.4)); kv = 2*np.pi*np.fft.fftshift(np.fft.fftfreq(M, L/M)); c0 = M//2
spec = {}
for key, ls in zip(['2', 'inf', '1'], fs.LS):
    F = np.abs(np.fft.fftshift(np.fft.fft2(np.fft.ifftshift(np.exp(-nrm[key](D)**2)))))
    ax_ = F[c0:, c0]; dg = np.array([F[c0+i, c0+i] for i in range(M//2)]); spec[key] = (ax_, dg)
    ax_k = kv[c0:]
    ax[2].semilogy(ax_k[:200], ax_[:200]/ax_[0], ls=ls, label={'2': '2-norm', 'inf': r'$\infty$-norm', '1': '1-norm'}[key]+' axis')
print("log10 FT/FT(0) at |k|=20: 2-norm", np.log10(spec['2'][0][int(20/(kv[1]-kv[0]))]/spec['2'][0][0]), " inf", np.log10(spec['inf'][0][int(20/(kv[1]-kv[0]))]/spec['inf'][0][0]))
ax[2].set_ylim(1e-12, 2); ax[2].set_xlabel(r'wavenumber $k_x$ ($k_y=0$)'); ax[2].set_ylabel(r'$|\hat\phi|/|\hat\phi(0)|$'); ax[2].legend(fontsize=8, loc='lower left')
# unit balls and kernel contours
t = np.linspace(0, 2*np.pi, 400); xx = np.cos(t); yy = np.sin(t)
ax[0].plot(xx, yy, 'k-', label='2-norm'); ax[0].plot([1, 1, -1, -1, 1], [1, -1, -1, 1, 1], 'r--', label=r'$\infty$-norm'); ax[0].plot([1, 0, -1, 0, 1], [0, 1, 0, -1, 0], 'b-.', label='1-norm')
ax[0].plot(xx/1.0, yy/3.0, 'c:', label=r'weighted, $a=(1,3)$'); ax[0].set_aspect('equal'); ax[0].set_xlabel('$x$'); ax[0].set_ylabel('$y$'); ax[0].legend(fontsize=7, loc='upper right', bbox_to_anchor=(1.0, 1.0)); ax[0].set_xlim(-1.4, 1.4); ax[0].set_ylim(-1.5, 1.9)
g1 = np.linspace(-2, 2, 201); G1, G2 = np.meshgrid(g1, g1); Dg = np.stack([G1, G2], -1)
for key, col, ls in (('2', 'k', '-'), ('inf', 'r', '--')): ax[1].contour(G1, G2, np.exp(-nrm[key](Dg)**2), levels=[0.1, 0.4, 0.8], colors=col, linestyles=ls, linewidths=1.1)
ax[1].contour(G1, G2, np.exp(-(G1**2+9*G2**2)), levels=[0.1, 0.4, 0.8], colors='c', linestyles=':', linewidths=1.1)
ax[1].set_aspect('equal'); ax[1].set_ylim(-2, 3.0); ax[1].set_xlabel('$x$'); ax[1].set_ylabel('$y$'); ax[1].plot([], [], 'k-', label='2-norm'); ax[1].plot([], [], 'r--', label=r'$\infty$-norm'); ax[1].plot([], [], 'c:', label='weighted'); ax[1].legend(fontsize=7, loc='upper right')
for a, tt in zip(ax, 'abc'): a.text(0.03, 0.9, f'({tt})', transform=a.transAxes)
fig.subplots_adjust(wspace=0.35); fs.save(fig, 'ch32_rbf2_norms', params=dict(M=M, L=L))
# interpolation test in 2D with Halton points
f2 = lambda p: np.sin(2*p[:, 0])*np.cos(3*p[:, 1])+p[:, 0]*p[:, 1]
for Nn in (50, 150):
  pts = qmc.Halton(2, seed=1).random(Nn); te = np.random.default_rng(0).random((2000, 2)); fy = f2(pts)
  for key in ['2', 'inf', '1']:
    best = (9, None, None)
    for e in np.logspace(-0.5, 1.2, 25):
        A = np.exp(-(e*nrm[key](pts[:, None]-pts[None]))**2)
        try: lam = np.linalg.solve(A, fy)
        except np.linalg.LinAlgError: continue
        ev = np.linalg.eigvalsh(A); cnd = np.linalg.cond(A)
        err = np.abs(np.exp(-(e*nrm[key](te[:, None]-pts[None]))**2)@lam-f2(te)).max()
        if cnd < 1e12 and err < best[0]: best = (err, e, (ev.min(), cnd))
    print(f"N={Nn} norm {key}: best err {best[0]:.2e} at eps={best[1]:.2f} lowest eig, cond={best[2]}")
# anisotropy: boundary-layer-like function, anisotropic node grid
f3 = lambda p: np.tanh((p[:, 1]-0.5)/0.05)*np.cos(p[:, 0])   # sharp in y
nx, ny = 8, 24; px = np.linspace(0, 1, nx); py = 0.5+0.5*np.sign(np.linspace(-1, 1, ny))*np.abs(np.linspace(-1, 1, ny))**1.6
P = np.array([(a, b) for a in px for b in py]); te = np.random.default_rng(1).random((1500, 2)); te[:, 1] = 0.5+(te[:, 1]-0.5)*0.4
print("anisotropic nodes:", P.shape, " dx=", px[1]-px[0], " min/max dy=", np.diff(py).min(), np.diff(py).max())
def aniso(sy, e):
    W = np.array([1., sy]); d = (P[:, None]-P[None])*W; A = np.exp(-(e*np.hypot(d[..., 0], d[..., 1]))**2)
    lam = np.linalg.lstsq(A, f3(P), rcond=None)[0]; dt = (te[:, None]-P[None])*W; cnd = np.linalg.cond(A)
    return np.abs(np.exp(-(e*np.hypot(dt[..., 0], dt[..., 1]))**2)@lam-f3(te)).max(), cnd
res = {}
for sy in (1., 3., 6., 10.):
    best = min(((aniso(sy, e)[0], e, aniso(sy, e)[1]) for e in np.logspace(-0.7, 1.3, 30) if aniso(sy, e)[1] < 1e12), key=lambda t: t[0]); res[sy] = best
    print(f"stretch s_y={sy}: best err {best[0]:.2e} at eps={best[1]:.2f}, cond {best[2]:.1e}")
