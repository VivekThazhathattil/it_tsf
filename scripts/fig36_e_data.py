"""ch36 part E: networks from data: correlation thresholds, visibility graphs, recurrence networks, transfer entropy, vortex network."""
import numpy as np, networkx as nx, sys, os, scipy.sparse as sp
from scipy import stats, linalg
from scipy.integrate import solve_ivp
from scipy.sparse.csgraph import connected_components, shortest_path
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
rng = np.random.default_rng(5)
# ---- correlation networks
Nn, T, ng, beta = 60, 250, 3, 0.8
f = rng.normal(size=(ng, T)); X = np.vstack([beta * f[g] + rng.normal(size=(Nn // ng, T)) for g in range(ng)]); Xn = rng.normal(size=(Nn, T))
iu = np.triu_indices(Nn, 1); r_d = np.corrcoef(X)[iu]; r_n = np.corrcoef(Xn)[iu]; same = (iu[0] // (Nn // ng)) == (iu[1] // (Nn // ng))
print('corr: pairs=%d; true within-group rho=beta^2/(1+beta^2)=%.3f; mean within %.3f mean between %.3f; null sd %.4f (1/sqrt(T)=%.4f)' % (len(r_d), beta ** 2 / (1 + beta ** 2), r_d[same].mean(), r_d[~same].mean(), r_n.std(), 1 / np.sqrt(T)))
m = len(r_d); zc = stats.norm.isf(0.05 / (2 * m)); rb = np.tanh(zc / np.sqrt(T - 3)); print('Bonferroni threshold |r|>%.4f ; uncorrected 5%% threshold %.4f' % (rb, np.tanh(1.96 / np.sqrt(T - 3))))
th = np.linspace(0, 0.6, 61); ed_d = [(abs(r_d) > t).sum() for t in th]; ed_n = [(abs(r_n) > t).sum() for t in th]
print('null edges at |r|>0.1: %d of %d (%.1f%%); at uncorrected 5%%: %d; at Bonferroni: %d. data edges at Bonferroni %d (within-group pairs %d)' % ((abs(r_n) > .1).sum(), m, 100 * (abs(r_n) > .1).mean(), (abs(r_n) > np.tanh(1.96 / np.sqrt(T - 3))).sum(), (abs(r_n) > rb).sum(), (abs(r_d) > rb).sum(), same.sum()))
def netstat(r, t):
    A = np.zeros((Nn, Nn)); A[iu] = abs(r) > t; A = A + A.T; G = nx.from_numpy_array(A); return nx.transitivity(G), nx.number_connected_components(G)
for t in (0.1, 0.2, 0.3, 0.4): print('  threshold %.1f data: transitivity %.3f comps %d | null: transitivity %.3f comps %d' % ((t,) + netstat(r_d, t) + netstat(r_n, t)))
# AR(1) independent pairs
def ar1(phi, n, T): 
    e = rng.normal(size=(n, T + 200)); x = np.zeros_like(e)
    for t in range(1, T + 200): x[:, t] = phi * x[:, t - 1] + e[:, t]
    return x[:, 200:]
rs = {}
for phi in (0.0, 0.9):
    x = ar1(phi, 4000, T); y = ar1(phi, 4000, T); xc = x - x.mean(1, keepdims=True); yc = y - y.mean(1, keepdims=True); rs[phi] = (xc * yc).sum(1) / np.sqrt((xc ** 2).sum(1) * (yc ** 2).sum(1))
    th_sd = np.sqrt((1 + phi ** 2) / ((1 - phi ** 2) * T)); print('AR(1) phi=%.1f: sd of r between independent series %.4f (Bartlett %.4f); P(|r|>0.1)=%.3f; P(p<0.05 naive)=%.3f' % (phi, rs[phi].std(), th_sd, (abs(rs[phi]) > 0.1).mean(), (abs(rs[phi]) > np.tanh(1.96 / np.sqrt(T - 3))).mean()))
fig, ax = plt.subplots(1, 3, figsize=(9.0, 2.9))
ax[0].semilogy(th, np.maximum(ed_d, 0.5), 'k-', label='data (3 groups)'); ax[0].semilogy(th, np.maximum(ed_n, 0.5), 'r--', label='independent series'); ax[0].axvline(rb, color='b', ls=':'); ax[0].set_xlabel('threshold $\\theta$ for $|r|$'); ax[0].set_ylabel('number of edges'); ax[0].legend(loc='upper right', fontsize=8)
ax[1].imshow(np.corrcoef(X), cmap='RdBu_r', vmin=-1, vmax=1); ax[1].set_xlabel('series $j$'); ax[1].set_ylabel('series $i$')
bins = np.linspace(-0.7, 0.7, 57); ax[2].hist(rs[0.0], bins, color='k', alpha=0.6, label='white noise, $\\phi=0$'); ax[2].hist(rs[0.9], bins, color='r', alpha=0.5, label='AR(1), $\\phi=0.9$'); ax[2].set_xlabel('$r$, independent pairs'); ax[2].set_ylabel('count (4000 pairs)'); ax[2].legend(loc='upper right', fontsize=8); ax[2].set_ylim(0, 800)
fig.tight_layout(); fs.save(fig, 'ch36_corrnet', params=dict(N=Nn, T=T, beta=beta))
# ---- horizontal visibility graph
def hvg_degrees(x):
    n = len(x); d = np.zeros(n, int)
    for i in range(n - 1):
        mx = -np.inf
        for j in range(i + 1, n):
            if mx < min(x[i], x[j]): d[i] += 1; d[j] += 1
            mx = max(mx, x[j])
            if mx >= x[i]: break
    return d
n = 40000; ser = {'iid uniform': rng.random(n)}
xl = np.empty(n); xl[0] = 0.3
for i in range(1, n): xl[i] = 4 * xl[i - 1] * (1 - xl[i - 1])
ser['logistic $r=4$'] = xl; ser['random walk'] = np.cumsum(rng.normal(size=n)); ser['sine + noise'] = np.sin(2 * np.pi * np.arange(n) / 50.) + 0.3 * rng.normal(size=n)
fig, ax = plt.subplots(figsize=(5.2, 3.3)); ks = np.arange(2, 21)
for (nm_, x), c, mk in zip(ser.items(), 'krbg', 'os^v'):
    d = hvg_degrees(x)[100:-100]; P = np.array([(d == k).mean() for k in ks]); ax.semilogy(ks, np.maximum(P, 1e-5), c + mk + '-', ms=3, lw=0.8, label=nm_); print('HVG %-16s mean degree %.3f  P(2)=%.4f P(3)=%.4f P(4)=%.4f' % (nm_, d.mean(), P[0], P[1], P[2]))
ax.semilogy(ks, (1 / 3) * (2 / 3) ** (ks - 2.0), 'k:', lw=2, label='iid theory $\\frac{1}{3}(\\frac{2}{3})^{k-2}$'); ax.set_ylim(1e-4, 1); ax.set_xlabel('degree $k$'); ax.set_ylabel('$P(k)$'); ax.legend(loc='upper right', fontsize=7.5)
fig.tight_layout(); fs.save(fig, 'ch36_hvg', params=dict(n=n))
# ---- recurrence networks (Rossler)
def rossler(c, nstep=1500, dts=0.15):
    f_ = lambda t, y: [-y[1] - y[2], y[0] + 0.2 * y[1], 0.2 + y[2] * (y[0] - c)]
    s = solve_ivp(f_, [0, 300 + nstep * dts], [1, 1, 1], t_eval=300 + dts * np.arange(nstep), rtol=1e-9, atol=1e-9); return s.y.T
sets = {'limit cycle ($c=3$)': rossler(3.0), 'chaos ($c=5.7$)': rossler(5.7)}
sets['Gaussian noise'] = rng.normal(size=(1500, 3)) * sets['chaos ($c=5.7$)'].std(0)
fig, ax = plt.subplots(1, 3, figsize=(9.0, 3.0))
for a_, (nm_, Y) in zip(ax, sets.items()):
    D = np.linalg.norm(Y[:, None] - Y[None], axis=2); eps = np.quantile(D[np.triu_indices(len(Y), 1)], 0.05); R = (D < eps) & ~np.eye(len(Y), dtype=bool)
    G = nx.from_numpy_array(R.astype(float)); nc, lab = connected_components(sp.csr_matrix(R)); big = np.where(lab == np.bincount(lab).argmax())[0]
    sp_ = shortest_path(sp.csr_matrix(R[np.ix_(big, big)]), unweighted=True); L = sp_[np.isfinite(sp_) & (sp_ > 0)].mean()
    print('RN %-20s eps=%.3f RR=%.3f mean degree %.1f transitivity %.3f avg path %.2f (largest comp %d/%d)' % (nm_, eps, R.sum() / (len(Y) * (len(Y) - 1)), R.sum(1).mean(), nx.transitivity(G), L, len(big), len(Y)))
    a_.imshow(R[:700, :700], cmap='Greys', origin='lower', aspect='equal'); a_.set_xlabel('time index $i$ (%s)' % nm_, fontsize=8); a_.set_ylabel('time index $j$')
fig.tight_layout(); fs.save(fig, 'ch36_recurrence', params=dict(RR=0.05))
# ---- transfer entropy, linear Gaussian
def te_lin(src, dst):
    y1, y0, x0 = dst[1:], dst[:-1], src[:-1]
    def rss(cols): 
        Z = np.column_stack(cols); b, *_ = np.linalg.lstsq(Z, y1, rcond=None); return np.mean((y1 - Z @ b) ** 2)
    return 0.5 * np.log(rss([y0]) / rss([y0, x0]))
def te_exact(a, c):
    # stationary cov of (x_t,y_t); x_t=a x_{t-1}+e ; y_t=a y_{t-1}+c x_{t-1}+eta
    F = np.array([[a, 0], [c, a]]); S = linalg.solve_discrete_lyapunov(F, np.eye(2)); 
    # y_t | y_{t-1}: var = 1 + c^2 Var(x_{t-1}|y_{t-1})
    vxy = S[0, 0] - S[0, 1] ** 2 / S[1, 1]; return 0.5 * np.log((1 + c ** 2 * vxy) / 1)
a = 0.5; cs = np.linspace(0, 0.6, 13); Tn = 2000; te_xy, te_yx, te_th, sur = [], [], [], []
for c in cs:
    x = np.zeros(Tn + 100); y = np.zeros(Tn + 100)
    for t in range(1, Tn + 100): x[t] = a * x[t - 1] + rng.normal(); y[t] = a * y[t - 1] + c * x[t - 1] + rng.normal()
    x, y = x[100:], y[100:]; te_xy.append(te_lin(x, y)); te_yx.append(te_lin(y, x)); te_th.append(te_exact(a, c))
    sur.append(np.percentile([te_lin(np.roll(x, rng.integers(50, Tn - 50)), y) for _ in range(200)], 95))
print('TE: c=0.3 exact %.4f est %.4f reverse %.4f; surrogate 95%% level %.4f; Granger log-ratio=2*TE' % (te_exact(a, .3), te_xy[list(cs).index(0.3) if 0.3 in cs else 6], te_yx[6], sur[6]))
for c, a1, a2, a3, a4 in zip(cs, te_xy, te_yx, te_th, sur): print('  c=%.2f TE x->y est %.4f exact %.4f ; y->x %.4f ; 95%% shift-surrogate %.4f' % (c, a1, a3, a2, a4))
fig, ax = plt.subplots(figsize=(5.2, 3.3)); ax.plot(cs, te_th, 'k-', label='exact $T_{X\\to Y}$'); ax.plot(cs, te_xy, 'ro', ms=3, label='estimate $X\\to Y$'); ax.plot(cs, te_yx, 'bs', ms=3, label='estimate $Y\\to X$'); ax.plot(cs, sur, 'g--', label='95% circular-shift surrogate')
ax.set_xlabel('coupling $c$'); ax.set_ylabel('transfer entropy (nats)'); ax.legend(loc='upper left', fontsize=8); fig.tight_layout(); fs.save(fig, 'ch36_te', params=dict(a=a, T=Tn))
# chain x -> y -> z
Tc = 400000; cc = 0.6; x = np.zeros(Tc); y = np.zeros(Tc); z = np.zeros(Tc)
e = rng.normal(size=(3, Tc))
for t in range(1, Tc): x[t] = 0.5 * x[t - 1] + e[0, t]; y[t] = 0.5 * y[t - 1] + cc * x[t - 1] + e[1, t]; z[t] = 0.5 * z[t - 1] + cc * y[t - 1] + e[2, t]
def rss(yv, cols): Z = np.column_stack(cols); b, *_ = np.linalg.lstsq(Z, yv, rcond=None); return np.mean((yv - Z @ b) ** 2)
z1, z0, y0, x0 = z[2:], z[1:-1], y[1:-1], x[1:-1]
print('chain: bivariate TE x->z = %.4f ; conditional TE x->z | y = %.5f ; TE y->z = %.4f ; TE x->y = %.4f' % (0.5 * np.log(rss(z1, [z0]) / rss(z1, [z0, x0])), 0.5 * np.log(rss(z1, [z0, y0]) / rss(z1, [z0, y0, x0])), 0.5 * np.log(rss(z1, [z0]) / rss(z1, [z0, y0])), te_lin(x, y)))
# ---- permutation entropy
def perm_entropy(x, d=3):
    from itertools import permutations
    idx = {p: i for i, p in enumerate(permutations(range(d)))}; cnt = np.zeros(len(idx))
    for i in range(len(x) - d + 1): cnt[idx[tuple(np.argsort(x[i:i + d]))]] += 1
    p = cnt / cnt.sum(); return -np.sum(p[p > 0] * np.log(p[p > 0])) / np.log(len(idx)), cnt
for nm_, x in (('iid', rng.random(30000)), ('logistic r=4', xl[:30000]), ('random walk', np.cumsum(rng.normal(size=30000))), ('sine+noise', ser['sine + noise'][:30000])):
    h, cnt = perm_entropy(x); print('permutation entropy d=3 %-14s normalised %.3f, patterns observed %d/6' % (nm_, h, (cnt > 0).sum()))
# ---- vortex network
N0 = 100; pos = rng.random((N0, 2)); G0 = rng.choice([-1., 1.], N0)
clus = np.array([0.72, 0.72]) + 0.04 * rng.normal(size=(15, 2)); dip = np.array([[0.25, 0.3], [0.25, 0.38]])
P = np.vstack([pos, clus, dip]); Gam = np.concatenate([G0, np.ones(15), [3., -3.]]); n = len(P)
Dm = np.linalg.norm(P[:, None] - P[None], axis=2) + np.eye(n); W = np.abs(Gam)[None, :] / (2 * np.pi * Dm); np.fill_diagonal(W, 0)  # W[i,j]: speed induced at i by j
Pm = W / W.sum(1, keepdims=True); pr = np.ones(n) / n
for _ in range(500): pr = 0.85 * pr @ Pm.T[::1].T * 0 + 0.85 * (pr @ Pm) + 0.15 / n  # walker moves i -> influencing vortices j
pr = pr / pr.sum(); s_in = W.sum(1)
print('vortex net: n=%d; PageRank mean background %.4f cluster %.4f dipole %.4f; induced speed at cluster vortex %.2f vs background %.2f (units 1/length)' % (n, pr[:N0].mean(), pr[N0:N0 + 15].mean(), pr[-2:].mean(), s_in[N0:N0 + 15].mean(), s_in[:N0].mean()))
ws = np.sort(W[np.triu_indices(n, 1)] + W.T[np.triu_indices(n, 1)])[::-1]; tot = ws.sum()
for q in (0.01, 0.05, 0.1, 0.2): print('  keep strongest %.0f%% of pairs: capture %.1f%% of total interaction weight' % (100 * q, 100 * ws[:int(q * len(ws))].sum() / tot))
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.3))
Ws = W + W.T; th_ = ws[int(0.05 * len(ws))]; ii, jj = np.where(np.triu(Ws, 1) > th_)
for i, j in zip(ii, jj): ax[0].plot(P[[i, j], 0], P[[i, j], 1], '-', color='0.7', lw=0.4, zorder=1)
sc = ax[0].scatter(P[:, 0], P[:, 1], c=np.log10(pr), s=12 + 25 * np.abs(Gam), cmap='viridis', edgecolor=np.where(Gam > 0, 'r', 'b'), linewidth=0.7, zorder=3); cb = fig.colorbar(sc, ax=ax[0], fraction=0.05); cb.set_label('$\\log_{10}$ PageRank', fontsize=8)
ax[0].set_xlabel('$x$'); ax[0].set_ylabel('$y$'); ax[0].set_xlim(-0.02, 1.02); ax[0].set_ylim(-0.02, 1.02)
qs = np.linspace(0.005, 1, 100); cap = [ws[:max(1, int(q * len(ws)))].sum() / tot for q in qs]; ax[1].plot(qs, cap, 'k-'); ax[1].plot([0, 1], [0, 1], 'r--'); ax[1].set_xlabel('fraction of pairs kept'); ax[1].set_ylabel('fraction of weight kept')
fig.tight_layout(); fs.save(fig, 'ch36_vortexnet', params=dict(N=n))
