"""PS2 batch: fractional Brownian motion paths, increment variance scaling, quadratic variation, increment correlation."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
rng = np.random.default_rng(7)
def fbm_cov(t, H): s, u = np.meshgrid(t, t); return 0.5 * (s**(2*H) + u**(2*H) - np.abs(s-u)**(2*H))
def fbm(n, H, T=1.0, z=None, m=1):
    t = np.linspace(T/n, T, n); L = np.linalg.cholesky(fbm_cov(t, H) + 1e-12*np.eye(n))
    z = rng.standard_normal((n, m)) if z is None else z
    return np.vstack([np.zeros((1, z.shape[1])), L @ z]), np.concatenate([[0], t])
Hs = [0.3, 0.5, 0.7]; col = ['b', 'k', 'r']
n = 1024; z = rng.standard_normal((n, 1))
# (a) paths with the same noise
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0))
out = {}
for H, c, ls in zip(Hs, col, fs.LS):
    B, t = fbm(n, H, z=z); ax[0].plot(t, B[:, 0], color=c, ls=ls, lw=1.0, label=f'$H={H}$')
ax[0].set_xlabel('$t$'); ax[0].set_ylabel('$B_H(t)$'); ax[0].set_ylim(-4.6, 0.6); ax[0].legend(loc='lower left')
# (b) variance of increments vs lag, averaged over paths
n2 = 512; m = 400; lags = np.unique(np.round(np.logspace(0, 2.2, 12)).astype(int)); slopes = {}
for H, c, ls in zip(Hs, col, fs.LS):
    B, t = fbm(n2, H, T=1.0, m=m); dt = t[1]
    v = np.array([np.mean((B[l:] - B[:-l])**2) for l in lags])
    sl = np.polyfit(np.log(lags*dt), np.log(v), 1)[0]; slopes[H] = sl
    ax[1].loglog(lags*dt, v, 'o', color=c, ms=3.5, mfc='none'); ax[1].loglog(lags*dt, (lags*dt)**(2*H), color=c, ls=ls, lw=1.0, label=f'$H={H}$, fit slope ${sl:.2f}$')
ax[1].set_xlabel(r'lag $\tau$'); ax[1].set_ylabel(r'$\langle(B_H(t+\tau)-B_H(t))^2\rangle$'); ax[1].legend(loc='lower right')
fig.tight_layout(); fs.save(fig, 'ch20_ps_fbm_paths_scaling', source_data=['simulated: Cholesky fBm'], params=dict(n=n, n2=n2, m=m, slopes=slopes))
print('slopes', slopes)
# (c) quadratic variation sum (dB)^2 vs number of steps, and (d) increment correlation
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0))
ns = [2**k for k in range(5, 11)]; qv = {}
for H, c, ls in zip(Hs, col, fs.LS):
    vals = []
    for nn in ns:
        B, t = fbm(nn, H, m=100); vals.append(np.mean(np.sum(np.diff(B, axis=0)**2, axis=0)))
    qv[H] = vals
    ax[0].loglog(ns, vals, 'o', color=c, ms=3.5, mfc='none'); ax[0].loglog(ns, np.array(ns, float)**(1-2*H), color=c, ls=ls, lw=1.0, label=f'$H={H}$: $n^{{1-2H}}$')
ax[0].set_xlabel('number of steps $n$ on $[0,1]$'); ax[0].set_ylabel(r'$\sum_i(\Delta B_i)^2$'); ax[0].set_ylim(0.03, 150); ax[0].legend(loc='upper left')
k = np.arange(1, 21)
for H, c, ls in zip(Hs, col, fs.LS):
    rho = 0.5*((k+1)**(2*H) - 2*k**(2*H) + np.abs(k-1)**(2*H)); ax[1].plot(k, rho, 'o' if False else 's', color=c, ms=3, ls=ls, lw=1.0, label=f'$H={H}$')
ax[1].axhline(0, color='0.5', lw=0.6); ax[1].set_xlabel('lag $k$ (in steps)'); ax[1].set_ylabel(r'$\rho(k)$ of increments'); ax[1].legend()
fig.tight_layout(); fs.save(fig, 'ch20_ps_fbm_qv_corr', source_data=['simulated: Cholesky fBm', 'analytic rho(k)'], params=dict(ns=ns))
print({H: [round(v, 3) for v in vals] for H, vals in qv.items()})
for H in Hs: print(H, 'rho1', 2**(2*H-1)-1, 'rho', [round(0.5*((j+1)**(2*H)-2*j**(2*H)+(j-1)**(2*H)), 4) for j in (1, 2, 5, 10)])
