"""wk3 item 30: G-equation (level set) for a corrugated flame front without flow: G_t = S_L |grad G|; cusp formation and flame length, checked against the exact Huygens construction."""
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
from scipy.spatial import cKDTree
N = 400; h = 1.0/N; xc = (np.arange(N) + .5)*h; X, Y = np.meshgrid(xc, xc, indexing='ij'); S = 1.0; a = 0.1; kk = 2*np.pi; y0 = 0.4
eta0 = lambda x: y0 + a*np.sin(kk*x)
# signed distance to the initial front (G<0 unburned above, G>0 burned below)
xs = np.linspace(-0.5, 1.5, 40001); pts = np.c_[xs, eta0(xs)]; tree = cKDTree(pts)
d, _ = tree.query(np.c_[X.ravel(), Y.ravel()]); d = d.reshape(N, N); G = np.where(Y > eta0(X), -d, d)
def ham(G):
    P = lambda f, s: np.roll(f, -s, axis=0)
    Dxm = (G - np.roll(G, 1, 0))/h; Dxp = (np.roll(G, -1, 0) - G)/h
    Gp = np.pad(G, ((0, 0), (1, 1)), mode='edge'); Dym = (G - Gp[:, :-2])/h; Dyp = (Gp[:, 2:] - G)/h
    # motion toward decreasing G (F=-S<0): Godunov with the opposite one-sided combination
    return np.sqrt(np.maximum(Dxp, 0)**2 + np.minimum(Dxm, 0)**2 + np.maximum(Dyp, 0)**2 + np.minimum(Dym, 0)**2)
def front_y(G, x):   # highest zero crossing in y for each column
    out = []
    for i in range(N):
        g = G[i]; j = np.where((g[:-1] > 0) & (g[1:] <= 0))[0]
        if len(j) == 0: out.append(np.nan); continue
        j = j[-1]; out.append(xc[j] + h*g[j]/(g[j] - g[j+1]))
    return np.array(out)
def length(G):
    ys = front_y(G, xc); return np.sum(np.hypot(np.diff(xc), np.diff(ys)))
times = [0.0, 0.1, 0.2, 0.3, 0.4]; dt = 0.3*h/S; t = 0.0; snaps = {}; Ls = [(0.0, length(G))]
step = 0; nxt = 0
while t < times[-1] - 1e-12:
    if nxt < len(times) and t >= times[nxt] - 1e-12: snaps[times[nxt]] = G.copy(); nxt += 1
    G1 = G + dt*S*ham(G); G = 0.5*(G + G1 + dt*S*ham(G1)); t += dt; step += 1
    if step % 10 == 0: Ls.append((t, length(G)))
snaps[times[-1]] = G.copy(); Ls = np.array(Ls)
# exact Huygens: union of discs radius S t around the initial front, top boundary
def exact(t, x):
    xp = np.linspace(-0.5, 1.5, 4001); e = eta0(xp)
    return np.array([np.max(e + np.sqrt(np.maximum((S*t)**2 - (xi - xp)**2, 0)*(np.abs(xi - xp) <= S*t) )) if False else np.max(np.where(np.abs(xi - xp) <= S*t, e + np.sqrt(np.maximum((S*t)**2 - (xi - xp)**2, 0)), -9)) for xi in x])
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.3)); cols = ['k', 'r', 'b', 'c', 'm']; lss = ['-', '--', '-.', ':', '-']
errs = {}
for c, ls, tt in zip(cols, lss, times):
    ys = front_y(snaps[tt], xc); ax[0].plot(xc, ys, color=c, ls=ls, label=r'$tS_L/\lambda=%.1f$' % tt)
    if tt > 0: ex = exact(tt, xc); errs[tt] = np.nanmax(np.abs(ys - ex)); ax[0].plot(xc[::25], ex[::25], 'o', color=c, ms=3, mfc='none')
ax[0].set_xlabel(r'$x/\lambda$'); ax[0].set_ylabel(r'$y/\lambda$'); ax[0].legend(fontsize=7, loc='upper center', ncol=3); ax[0].set_ylim(0.2, 1.15)
tc = 1/(S*a*kk**2)
# exact length vs t from the exact construction
tl = np.linspace(0, 0.4, 41); Le = []
xf = np.linspace(0, 1, 2001)
for tt in tl:
    ye = exact(tt, xf) if tt > 0 else eta0(xf); Le.append(np.sum(np.hypot(np.diff(xf), np.diff(ye))))
ax[1].plot(Ls[:, 0], Ls[:, 1], 'k-', label='level-set solution'); ax[1].plot(tl, Le, 'r--', label='Huygens construction'); ax[1].axvline(tc, color='b', ls='-.', label=r'$t_c=1/(S_La k^2)$')
ax[1].set_xlabel(r'$tS_L/\lambda$'); ax[1].set_ylabel(r'front length$/\lambda$'); ax[1].legend(fontsize=8, loc='lower left')
fig.tight_layout(); fs.save(fig, 'ch28_wk_levelset', params=dict(N=N, a=a, S=S))
print('tc', tc, 'errors vs exact (max abs, grid h=%.4f)' % h, errs); print('length t=0', Ls[0, 1], 'exact', Le[0], 'sinus length analytic ~', 'L at 0.1,0.2,0.3,0.4 sim', [round(float(np.interp(q, Ls[:, 0], Ls[:, 1])), 4) for q in (0.1, 0.2, 0.3, 0.4)], 'exact', [round(Le[i], 4) for i in (10, 20, 30, 40)])
print('flat-front check: peak y at t=0.4 sim', np.nanmax(front_y(snaps[0.4], xc)), 'expected', y0 + a + S*0.4)
