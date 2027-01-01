"""Figures for chapter 22 (part c): IB, rate-distortion, MI estimation, VI, PAC-Bayes, maxent, inverse problems."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
from figstyle import plt, LS
from scipy import stats, optimize, integrate
from scipy.spatial import cKDTree
from scipy.special import digamma
rng = np.random.default_rng(24)

# ---- Information bottleneck
nx = 12; xs = np.arange(nx); pyx = np.stack([1 / (1 + np.exp(-(xs - 5.5) * 0.9)), 1 - 1 / (1 + np.exp(-(xs - 5.5) * 0.9))], 1)  # p(y|x)
px = np.full(nx, 1 / nx); pxy = px[:, None] * pyx; py = pxy.sum(0)
def mi(p): a = p.sum(1, keepdims=True); b = p.sum(0, keepdims=True); m = p > 0; return float((p[m] * np.log2(p[m] / (a @ b)[m])).sum())
IXY = mi(pxy)
def ib(beta, nt, iters=600, seed=0):
    r = np.random.default_rng(seed); q = r.dirichlet(np.ones(nt), nx)  # q(t|x)
    for _ in range(iters):
        qt = px @ q + 1e-30; qyt = (q * px[:, None]).T @ pyx / qt[:, None]
        dkl = np.array([[np.sum(pyx[i] * np.log2(pyx[i] / np.maximum(qyt[t], 1e-30))) for t in range(nt)] for i in range(nx)])
        lg = np.log2(qt)[None, :] - beta * dkl; lg -= lg.max(1, keepdims=True); q = 2 ** lg; q /= q.sum(1, keepdims=True)
    qt = px @ q; pxt = q * px[:, None]; ptY = (pxt.T @ pyx)
    return mi(pxt), mi(ptY)
pts = [ib(b, 6, seed=s) for b in np.logspace(-0.3, 2.5, 40) for s in range(2)]
pts = np.array(pts)
fig, ax = plt.subplots(figsize=(4.8, 3.4))
ax.plot(pts[:, 0], pts[:, 1], 'ko', ms=3, label='IB solutions (6 cluster labels)')
ax.axhline(IXY, color='r', ls='--', label=r'$I(X;Y)$'); ax.plot([0, 1.2], [0, 1.2], 'b:', lw=1, label='slope 1')
ax.axvline(np.log2(6), color='g', ls='-.', lw=0.8)
ax.set_xlabel(r'compression: $I(X;T)$ (bits)'); ax.set_ylabel(r'relevance: $I(T;Y)$ (bits)'); ax.legend(fontsize=8, loc='lower right')
fs.save(fig, 'ch22_ib', params=dict(nx=nx))
print('IB IXY', IXY, 'H(X)', np.log2(nx), 'pts max IT;Y', pts[:, 1].max(), 'at IXT', pts[pts[:, 1].argmax(), 0], 'beta low:', pts[:2])
# 1 bit and 2 clusters
b1 = [ib(b, 2, seed=s) for b in [100.] for s in range(3)]; print('2 clusters, beta 100', b1)

# ---- Gaussian reverse water-filling & PCA autoencoder
k = np.arange(1, 65); lam = k ** (-5 / 3.); lam /= lam.sum()
def rd(theta): return 0.5 * np.log2(np.maximum(lam / theta, 1)).sum(), np.minimum(lam, theta).sum()
th = np.logspace(-6, np.log10(lam.max()), 300); RD = np.array([rd(t) for t in th])
fig, axs = plt.subplots(1, 2, figsize=(8.0, 3.2)); t0 = 0.004
axs[0].loglog(k, lam, 'ko', ms=3, label='component variances $\\lambda_k$'); axs[0].axhline(t0, color='r', ls='--', label='water level $\\theta$')
axs[0].set_xlabel('mode index $k$'); axs[0].set_ylabel('variance (fraction of total)'); axs[0].legend(fontsize=8)
Dpca = np.array([lam[m:].sum() for m in range(0, 21)])
axs[1].semilogx(RD[:, 1], RD[:, 0], 'k-', label='Gaussian $R(D)$')
Rm = np.array([np.interp(d_, RD[:, 1], RD[:, 0]) for d_ in Dpca[1:13]])
axs[1].plot(Dpca[1:13], Rm, 'ro', ms=3.5, label='$D$ reached by keeping $m$ PCA modes')
for m in (1, 2, 4, 8, 12): axs[1].annotate(f'$m={m}$', (Dpca[m], Rm[m - 1]), textcoords='offset points', xytext=(5, 4), fontsize=8)
axs[1].set_xlim(0.8, 0.01); axs[1].set_xlabel('distortion $D$ (fraction of total variance)'); axs[1].set_ylabel('minimum rate $R(D)$ (bits per snapshot)'); axs[1].legend(fontsize=8, loc='upper left')
fs.save(fig, 'ch22_rdae', params=dict(d=64))
print('RD: lam1', lam[0], 'theta', t0, rd(t0), 'modes above', (lam > t0).sum(), 'Dpca', Dpca[[1,2,4,8,12]], 'Rm', Rm[[0,1,3,7,11]])

# ---- MI estimation
def ksg(x, y, kk=4):
    x = x.reshape(len(x), -1); y = y.reshape(len(y), -1); n = len(x); z = np.hstack([x, y]); tz = cKDTree(z)
    e = tz.query(z, kk + 1, p=np.inf)[0][:, -1]
    tx, ty = cKDTree(x), cKDTree(y)
    nx_ = np.array([len(tx.query_ball_point(x[i], e[i] - 1e-12, p=np.inf)) - 1 for i in range(n)])
    ny_ = np.array([len(ty.query_ball_point(y[i], e[i] - 1e-12, p=np.inf)) - 1 for i in range(n)])
    return digamma(kk) + digamma(n) - np.mean(digamma(nx_ + 1) + digamma(ny_ + 1))
def plug(x, y, b=20):
    h = np.histogram2d(x, y, b)[0]; p = h / h.sum(); a = p.sum(1, keepdims=True); c = p.sum(0, keepdims=True); m = p > 0
    return float((p[m] * np.log(p[m] / (a @ c)[m])).sum())
rho = 0.8; Itrue = -0.5 * np.log(1 - rho ** 2); ns = [50, 100, 200, 500, 1000, 2000, 5000]; R = 12
res = {nm: [] for nm in ('plug', 'ksg')}
for n in ns:
    a, b = [], []
    for _ in range(R):
        z = rng.multivariate_normal([0, 0], [[1, rho], [rho, 1]], n); a.append(plug(z[:, 0], z[:, 1])); b.append(ksg(z[:, 0], z[:, 1]))
    res['plug'].append((np.mean(a), np.std(a))); res['ksg'].append((np.mean(b), np.std(b)))
fig, ax = plt.subplots(figsize=(4.9, 3.4))
for nm, c, mk, lab in [('plug', 'r', 's', 'histogram plug-in (20 bins/axis)'), ('ksg', 'b', 'o', 'KSG ($k=4$)')]:
    m = np.array(res[nm]); ax.errorbar(ns, m[:, 0], m[:, 1], color=c, marker=mk, ms=4, ls='--', capsize=2, label=lab)
ax.axhline(Itrue, color='k', label=f'true $I={Itrue:.3f}$ nats'); ax.set_xscale('log'); ax.set_xlabel('number of samples $n$'); ax.set_ylabel('estimated $I(X;Y)$ (nats)'); ax.legend(fontsize=8)
fs.save(fig, 'ch22_miest', params=dict(rho=rho))
print('MI true', Itrue, {k_: np.array(v).round(3).tolist() for k_, v in res.items()})

# strong dependence & DV
n = 1000; sz_ = np.logspace(-2.7, 0.3, 14); true_, k_est, dv_est, dv_sd, k_sd = [], [], [], [], []
for s in sz_:
    I = 0.5 * np.log(1 + 1 / s ** 2); true_.append(I); ke, de = [], []
    for _ in range(8):
        X = rng.normal(size=n); Y = X + s * rng.normal(size=n); ke.append(ksg(X, Y))
        T = lambda x, y: -0.5 * (y - x) ** 2 / s ** 2 + 0.5 * y ** 2 / (1 + s ** 2) - 0.5 * np.log(s ** 2 / (1 + s ** 2))  # log p(y|x)/p(y)
        Yp = rng.permutation(Y); mx = T(X, Yp).max(); lme = mx + np.log(np.mean(np.exp(T(X, Yp) - mx)))
        de.append(T(X, Y).mean() - lme)
    k_est.append(np.mean(ke)); dv_est.append(np.mean(de)); k_sd.append(np.std(ke)); dv_sd.append(np.std(de))
fig, ax = plt.subplots(figsize=(4.9, 3.4)); true_ = np.array(true_)
ax.plot(true_, true_, 'k-', label='truth'); ax.errorbar(true_, k_est, k_sd, color='b', marker='o', ms=3, ls='--', capsize=2, label='KSG ($n=1000$)')
ax.errorbar(true_, dv_est, dv_sd, color='r', marker='s', ms=3, ls='-.', capsize=2, label='Donsker--Varadhan, exact critic')
ax.axhline(np.log(n), color='g', ls=':', label=r'$\ln n$'); ax.set_ylim(0, 10); ax.set_xlim(0, 10)
ax.set_xlabel('true $I(X;Y)$ (nats)'); ax.set_ylabel('estimate (nats)'); ax.legend(fontsize=8)
fs.save(fig, 'ch22_miceil', params=dict(n=n))
print('ceil: true', true_.round(2), 'ksg', np.round(k_est, 2), 'dv', np.round(dv_est, 2), 'ln n', np.log(n))

# ---- VI: factorised Gaussian
rho = 0.9; S = np.array([[1, rho], [rho, 1]]); Lam = np.linalg.inv(S)
fig, ax = plt.subplots(figsize=(4.0, 4.0)); th = np.linspace(0, 2 * np.pi, 200); circ = np.vstack([np.cos(th), np.sin(th)])
for sc, ls in [(1, '-'), (2, '-')]:
    ax.plot(*(np.linalg.cholesky(S) @ circ * sc), 'k' + ls, lw=1.2 if sc == 1 else 0.7, label='exact posterior' if sc == 1 else None)
    v = 1 / np.diag(Lam); ax.plot(*(np.sqrt(v)[:, None] * circ * sc), 'r--', lw=1.2 if sc == 1 else 0.7, label=r'mean-field ($q=q_1q_2$, KL$(q\|p)$)' if sc == 1 else None)
    ax.plot(*(np.sqrt(np.diag(S))[:, None] * circ * sc), 'b-.', lw=1.2 if sc == 1 else 0.7, label=r'marginal widths (KL$(p\|q)$)' if sc == 1 else None)
ax.set_aspect('equal'); ax.set_xlabel('$\\theta_1$'); ax.set_ylabel('$\\theta_2$'); ax.legend(fontsize=7, loc='lower right')
fs.save(fig, 'ch22_vi', params=dict(rho=rho))
v = 1 / np.diag(Lam); Dqp = 0.5 * (np.trace(Lam @ np.diag(v)) - 2 + np.log(np.linalg.det(S) / np.prod(v)))
print('VI var', v, 'D(q||p)', Dqp, 'D(p||q) with q=marginals', 0.5 * (np.trace(np.linalg.inv(np.eye(2)) @ S) - 2 + np.log(1 / np.linalg.det(S))))

# ---- PAC-Bayes
nn = np.logspace(2, 6, 100); fig, ax = plt.subplots(figsize=(4.9, 3.3)); Lh = 0.10; dl = 0.05
for KL, c, ls in [(5, 'k', '-'), (50, 'r', '--'), (500, 'b', '-.'), (5000, 'c', ':')]:
    ax.semilogx(nn, Lh + np.sqrt((KL + np.log(2 * np.sqrt(nn) / dl)) / (2 * nn)), color=c, ls=ls, label=f'KL $={KL}$ nats')
ax.axhline(Lh, color='0.6', lw=0.8); ax.set_ylim(0.05, 1.0); ax.set_xlabel('training-set size $n$'); ax.set_ylabel('upper bound on true error'); ax.legend(fontsize=8)
fs.save(fig, 'ch22_pacbayes', params=dict(Lh=Lh, delta=dl))
for KL in (5, 50, 500, 5000): print('PAC', KL, [round(Lh + np.sqrt((KL + np.log(2 * np.sqrt(n_) / dl)) / (2 * n_)), 3) for n_ in (1e3, 1e4, 1e5, 1e6)])

# ---- max entropy with fourth moment
xg = np.linspace(-8, 8, 4001)
def moments(a, b):
    w = np.exp(-a * xg ** 2 - b * xg ** 4); Z = np.trapezoid(w, xg); return np.trapezoid(w * xg ** 2, xg) / Z, np.trapezoid(w * xg ** 4, xg) / Z, Z
fig, ax = plt.subplots(figsize=(4.9, 3.4)); out = {}
for kap, c, ls in [(1.8, 'b', '-.'), (2.4, 'r', '--')]:
    sol = optimize.fsolve(lambda p: np.array(moments(*p)[:2]) - [1, kap], [0.5, 0.05]); a, b = sol; Z = moments(a, b)[2]
    ax.semilogy(xg, np.exp(-a * xg ** 2 - b * xg ** 4) / Z, c, ls=ls, label=f'flatness {kap}'); out[kap] = (a, b)
ax.semilogy(xg, stats.norm.pdf(xg), 'k-', label='Gaussian (flatness 3)'); ax.semilogy(xg, np.exp(-np.sqrt(2) * np.abs(xg)) / np.sqrt(2), 'g:', label='Laplace (flatness 6)')
ax.set_xlim(-6, 6); ax.set_ylim(1e-6, 1); ax.set_xlabel("$u'/\\sigma$"); ax.set_ylabel('pdf'); ax.legend(fontsize=8)
fs.save(fig, 'ch22_maxent', params=dict(flat=[1.8, 2.4]))
print('maxent params', out, [moments(*out[k_]) for k_ in out])

# ---- inverse problem: backward heat equation information per mode
km = np.arange(1, 41); nu_t = 2e-3; s = np.exp(-km ** 2 * np.pi ** 2 * nu_t); lamp = km ** -2.0
fig, ax = plt.subplots(figsize=(5.0, 3.4))
for sg, c, ls in [(1e-1, 'k', '-'), (1e-2, 'r', '--'), (1e-3, 'b', '-.'), (1e-4, 'c', ':')]:
    bits = 0.5 * np.log2(1 + s ** 2 * lamp / sg ** 2); ax.semilogy(km, np.maximum(bits, 1e-4), color=c, ls=ls, label=f'noise $\\sigma={sg:g}$'); print('inv sigma', sg, 'total bits', bits.sum(), 'modes>0.5bit', (bits > 0.5).sum())
ax.axhline(0.5, color='0.6', lw=0.8); ax.set_ylim(1e-3, 20); ax.set_xlabel('Fourier mode $k$ of the initial field'); ax.set_ylabel('information gained (bits)'); ax.legend(fontsize=8)
fs.save(fig, 'ch22_inverse', params=dict(nu_t=nu_t))
print('s', s[[0, 4, 9, 19]], 'lamp', lamp[[0, 4, 9]])
