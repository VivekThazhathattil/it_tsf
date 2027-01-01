"""wk3 item 34: memory in a chaotic system seen through one variable: Lorenz-63 autocorrelation, lagged mutual information, loss of memory of initial state, and non-Markov prediction from a scalar record."""
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.spatial import cKDTree
sg, r, b = 10., 28., 8/3
f = lambda t, s: [sg*(s[1] - s[0]), r*s[0] - s[1] - s[0]*s[2], s[0]*s[1] - b*s[2]]
dt = 0.02; T = 4000.; tt = np.arange(0, T, dt)
s0 = solve_ivp(f, [0, 50], [1, 1, 1], rtol=1e-10, atol=1e-12).y[:, -1]
S = solve_ivp(f, [0, T], s0, t_eval=tt, rtol=1e-9, atol=1e-11, method='DOP853').y.T
x = S[:, 0]; n = len(x)
def acf(v, nl):
    v = v - v.mean(); c = np.array([np.mean(v[:n - k]*v[k:]) for k in range(nl)]); return c/c[0]
nl = int(8/dt); lags = np.arange(nl)*dt
rx = acf(x, nl); rx2 = acf(x**2, nl); rz = acf(S[:, 2], nl)
def mi(a, c, B=24):
    h, _, _ = np.histogram2d(a, c, bins=B); p = h/h.sum(); px = p.sum(1, keepdims=True); py = p.sum(0, keepdims=True); m = p > 0
    return np.sum(p[m]*np.log2(p[m]/(px @ py)[m]))
mil = np.array([mi(x[:n - k], x[k:]) for k in range(0, nl, 5)]); lag_mi = lags[::5]
# Lyapunov exponent from twin trajectories
d0 = 1e-8; a = s0.copy(); bb = s0 + np.array([d0, 0, 0]); lam = 0.; ts = 0.5; nre = 4000
for i in range(nre):
    a = solve_ivp(f, [0, ts], a, rtol=1e-11, atol=1e-13).y[:, -1]; bb = solve_ivp(f, [0, ts], bb, rtol=1e-11, atol=1e-13).y[:, -1]
    dd = np.linalg.norm(bb - a); lam += np.log(dd/d0); bb = a + (bb - a)*d0/dd
lam /= nre*ts
# prediction of x(t+0.5) by kNN regression from (i) x_t, (ii) x_t, x_{t-0.1}, (iii) full state
H = int(0.5/dt); L = int(0.1/dt); idx = np.arange(L, n - H); tr = idx[:len(idx)*3//4]; te = idx[len(idx)*3//4:][::5]
def knn_rmse(feat, k=8):
    tree = cKDTree(feat[tr]); _, nb = tree.query(feat[te], k=k); pred = x[tr + H][nb].mean(1); return np.sqrt(np.mean((pred - x[te + H])**2))
sd = x.std()
feats = {'x only': x[:, None], 'x, x(t-0.1)': np.c_[x, np.r_[x[:L], x[:-L]]], 'x, x(t-0.1), x(t-0.2)': np.c_[x, np.r_[x[:L], x[:-L]], np.r_[x[:2*L], x[:-2*L]]], 'full state (x,y,z)': S}
rm = {k: knn_rmse(v)/sd for k, v in feats.items()}
fig, ax = plt.subplots(1, 3, figsize=(7.8, 3.0))
ax[0].plot(lags, rx, 'k-', label='$x$'); ax[0].plot(lags, rx2, 'r--', label='$x^2$'); ax[0].plot(lags, rz, 'b-.', label='$z$'); ax[0].set_xlabel('lag $\\tau$'); ax[0].set_ylabel('autocorrelation'); ax[0].legend(fontsize=8)
ax[1].plot(lag_mi, mil, 'k-'); ax[1].set_xlabel('lag $\\tau$'); ax[1].set_ylabel(r'$I(x_t;x_{t+\tau})$ (bit)')
ks = list(rm); ax[2].bar(range(4), [rm[k] for k in ks], color=['k', 'r', 'b', 'c'], edgecolor='k'); ax[2].set_xticks(range(4)); ax[2].set_xticklabels(['$x$', '2 pts', '3 pts', '$x,y,z$'], fontsize=8); ax[2].set_ylabel(r'rel. rms error, $x(t+0.5)$', fontsize=9)
fig.tight_layout(); fs.save(fig, 'ch23_wk_memory', params=dict(dt=dt, T=T))
tc = lags[np.argmax(rx < np.exp(-1))]; print('lambda', lam, 'acf(x) e-fold time', tc, 'acf x at 1,2,4', [round(float(np.interp(q, lags, rx)), 3) for q in (1, 2, 4)], 'acf x^2 at 1,2,4', [round(float(np.interp(q, lags, rx2)), 3) for q in (1, 2, 4)])
print('MI at lag 0,0.5,1,2,4,8', [round(float(np.interp(q, lag_mi, mil)), 3) for q in (0.001, .5, 1, 2, 4, 7.9)], 'sigma_x', sd); print('knn rmse/sd', rm)
print('independent-sample MI floor approx', (24-1)**2/(2*n*np.log(2)))
