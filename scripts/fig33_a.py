"""ch33 figures, part A: learning problem, bias-variance, regularisation, regression, SVM, kernels."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, itertools, figstyle as fs
from figstyle import plt, LS
from scipy.stats import norm
from numpy.polynomial import Legendre as Lg
rng = np.random.default_rng(33)
def design(x, d, lo=0., hi=1.):
    t = 2 * (x - lo) / (hi - lo) - 1
    return np.polynomial.legendre.legvander(t, d)

# ---- Fig 1: risk, Bayes predictor, ERM fit
def f_vd(y, A=26.): return 1 - np.exp(-y / A)
n, sig = 30, 0.08
x = rng.uniform(0, 60, n); y = f_vd(x) + sig * rng.standard_normal(n)
X = design(x, 3, 0, 60); b = np.linalg.lstsq(X, y, rcond=None)[0]
xt = rng.uniform(0, 60, 200000); yt = f_vd(xt) + sig * rng.standard_normal(xt.size)
pred = lambda z: design(z, 3, 0, 60) @ b
Remp = np.mean((y - pred(x))**2); Rtest = np.mean((yt - pred(xt))**2); Rbayes = sig**2
print('F1 Remp %.5f Rtrue %.5f Bayes %.5f excess %.5f' % (Remp, Rtest, Rbayes, Rtest - Rbayes))
fig, ax = plt.subplots(); g = np.linspace(0, 60, 300)
ax.plot(x, y, 'o', mfc='none', c='b', label='training pairs $(x_i,y_i)$')
ax.plot(g, f_vd(g), 'k-', label=r'Bayes predictor $f^*(x)=\mathrm{E}[y|x]$')
ax.plot(g, pred(g), 'r--', label='empirical-risk minimiser (cubic)')
ax.set_xlabel('$x=y^+$ (wall distance in wall units)'); ax.set_ylabel('$y$ (damping factor)'); ax.legend(loc='lower right')
fs.save(fig, 'ch33_risk', params=dict(n=n, sigma=sig))

# ---- Fig 2: losses
fig, axs = plt.subplots(1, 2, figsize=(7, 3.1)); r = np.linspace(-3, 3, 400)
axs[0].plot(r, r**2, 'k-', label='squared'); axs[0].plot(r, np.abs(r), 'r--', label='absolute')
axs[0].plot(r, np.log1p(np.exp(-r)) / np.log(2), 'b-.', label='logistic (margin $m$)')
axs[0].plot(r, (r < 0).astype(float), 'c:', label='0-1 (margin $m$)')
axs[0].set_ylim(0, 4); axs[0].set_xlabel('residual $y-\\hat y$ or margin $m=y\\,s$'); axs[0].set_ylabel('loss'); axs[0].legend(fontsize=8)
s = rng.lognormal(0, 0.8, 400); c = np.linspace(0.2, 4, 400)
R2 = [np.mean((s - ci)**2) for ci in c]; R1 = [np.mean(np.abs(s - ci)) for ci in c]
axs[1].plot(c, np.array(R2) / max(R2[0], 1e-9), 'k-', label='squared risk (scaled)'); axs[1].plot(c, np.array(R1) / R1[0], 'r--', label='absolute risk (scaled)')
axs[1].axvline(s.mean(), c='k', ls=':'); axs[1].axvline(np.median(s), c='r', ls=':')
axs[1].set_xlabel('constant prediction $c$'); axs[1].set_ylabel('scaled empirical risk'); axs[1].legend(fontsize=8)
axs[1].annotate('mean', (s.mean(), 0.1), xytext=(s.mean() + 0.2, 0.25), fontsize=8); axs[1].annotate('median', (np.median(s), 0.1), xytext=(np.median(s) - 0.9, 0.02), fontsize=8)
print('F2 mean %.3f median %.3f' % (s.mean(), np.median(s)), 'sq risk at mean', np.mean((s - s.mean())**2), 'at median', np.mean((s - np.median(s))**2),
      'abs risk at mean %.4f at median %.4f' % (np.mean(np.abs(s - s.mean())), np.mean(np.abs(s - np.median(s)))))
fig.tight_layout(); fs.save(fig, 'ch33_losses')

# ---- Fig 3: winner's curse
nn = 50; Ms = np.unique(np.round(np.logspace(0, 4, 25)).astype(int)); rep = 400
best = np.array([[rng.binomial(nn, 0.5, M).min() / nn for _ in range(rep)] for M in Ms]).mean(1)
for M in (1, 10, 100, 1000, 10000):
    i = list(Ms).index(M) if M in Ms else None
    print('F3 M=%d mean best train err %.3f hoeff %.3f' % (M, best[np.argmin(abs(Ms - M))], 0.5 - np.sqrt(np.log(M) / (2 * nn))))
fig, ax = plt.subplots(); ax.semilogx(Ms, best, 'k-o', ms=3, label='best training error of $M$ random classifiers')
ax.semilogx(Ms, np.maximum(0.5 - np.sqrt(np.log(Ms) / (2 * nn)), 0), 'r--', label=r'$\frac{1}{2}-\sqrt{\ln M/(2n)}$ (Hoeffding + union bound)')
ax.axhline(0.5, c='b', ls='-.', label='true error of every classifier'); ax.set_xlabel('number of candidate classifiers $M$'); ax.set_ylabel('error rate'); ax.legend(fontsize=8, loc='lower left'); ax.set_ylim(0, 0.6)
fs.save(fig, 'ch33_gap', params=dict(n=nn, rep=rep))

# ---- Fig 4: no free lunch
pts = list(itertools.product([0, 1], repeat=3)); P = np.array(pts)
targets = list(itertools.product([0, 1], repeat=8))
def monotone(f): return all(not (all(a <= b for a, b in zip(pts[i], pts[j])) and f[i] > f[j]) for i in range(8) for j in range(8))
mono = [f for f in targets if monotone(f)]; print('F4 #monotone', len(mono))
def learner(kind, tr, ftr):
    out = {}
    maj = int(sum(ftr) * 2 > len(ftr))
    for j in range(8):
        if j in tr: continue
        d = np.array([np.sum(P[j] != P[i]) for i in tr]); nb = np.where(d == d.min())[0]
        nnv = int(sum(ftr[k] for k in nb) * 2 > len(nb))
        out[j] = {'majority': maj, 'nearest': nnv, 'anti-nearest': 1 - nnv}[kind]
    return out
res = {}
for kind in ('majority', 'nearest', 'anti-nearest'):
    for name, fam in (('all 256', targets), ('20 monotone', mono)):
        accs = []
        for tr in itertools.combinations(range(8), 5):
            for f in fam:
                o = learner(kind, tr, [f[i] for i in tr]); accs.append(np.mean([o[j] == f[j] for j in o]))
        res[(kind, name)] = np.mean(accs)
for k, v in res.items(): print('F4', k, '%.4f' % v)
fig, ax = plt.subplots(); w = 0.35; kinds = ['majority', 'nearest', 'anti-nearest']
ax.bar(np.arange(3) - w / 2, [res[(k, 'all 256')] for k in kinds], w, color='w', edgecolor='k', hatch='//', label='average over all $256$ targets')
ax.bar(np.arange(3) + w / 2, [res[(k, '20 monotone')] for k in kinds], w, color='w', edgecolor='r', hatch='..', label='average over the $20$ monotone targets')
ax.axhline(0.5, c='b', ls='--'); ax.set_xticks(range(3)); ax.set_xticklabels(['majority', '1-NN', 'anti-1-NN']); ax.set_ylabel('accuracy on unseen inputs'); ax.set_ylim(0, 0.85); ax.legend(fontsize=8, loc='upper left')
fs.save(fig, 'ch33_nfl')

# ---- Fig 5: bias-variance
ftrue = lambda t: np.sin(2 * np.pi * t); n, sg, R = 20, 0.3, 600; xg = np.linspace(0, 1, 200)
degs = range(1, 10); bias2, var, test = [], [], []; fits = {}
for d in degs:
    F = []
    for _ in range(R):
        xs = (np.arange(n) + 0.5) / n; ys = ftrue(xs) + sg * rng.standard_normal(n)
        F.append(design(xg, d) @ np.linalg.lstsq(design(xs, d), ys, rcond=None)[0])
    F = np.array(F); fits[d] = F; m = F.mean(0)
    bias2.append(np.mean((m - ftrue(xg))**2)); var.append(np.mean(F.var(0))); test.append(bias2[-1] + var[-1] + sg**2)
for d, a, b_, t in zip(degs, bias2, var, test): print('F5 d=%d bias2 %.4f var %.4f total %.4f' % (d, a, b_, t))
fig, axs = plt.subplots(1, 3, figsize=(8.4, 2.8), sharey=False)
for ax, d in zip(axs[:2], (1, 9)):
    for k in range(15): ax.plot(xg, fits[d][k], c='0.6', lw=0.6)
    ax.plot(xg, ftrue(xg), 'k-', lw=1.8, label='truth'); ax.plot(xg, fits[d].mean(0), 'r--', label='mean of fits'); ax.set_ylim(-2, 2)
    ax.set_xlabel('$x$'); ax.set_ylabel('$\\hat f(x)$'); ax.legend(fontsize=7, loc='lower left')
axs[2].plot(list(degs), bias2, 'k-o', ms=3, label='bias$^2$'); axs[2].plot(list(degs), var, 'r--s', ms=3, label='variance')
axs[2].plot(list(degs), test, 'b-.^', ms=3, label='expected test error'); axs[2].axhline(sg**2, c='c', ls=':', label='noise $\\sigma^2$')
axs[2].set_yscale('log'); axs[2].set_xlabel('polynomial degree'); axs[2].set_ylabel('error'); axs[2].legend(fontsize=7)
fig.tight_layout(); fs.save(fig, 'ch33_biasvar', params=dict(n=n, sigma=sg, reps=R))

# ---- Fig 6: learning curves
ns = [10, 12, 14, 20, 30, 50, 80, 130, 200]; fig, ax = plt.subplots(); xt = np.linspace(0, 1, 400)
for d, col, ls in ((1, 'b', '-'), (7, 'r', '--')):
    tr, te = [], []
    for nn_ in ns:
        a = b_ = 0
        for _ in range(150):
            xs = (np.arange(nn_) + 0.5) / nn_; ys = ftrue(xs) + sg * rng.standard_normal(nn_)
            w = np.linalg.lstsq(design(xs, d), ys, rcond=None)[0]
            a += np.mean((design(xs, d) @ w - ys)**2); b_ += np.mean((design(xt, d) @ w - ftrue(xt))**2) + sg**2
        tr.append(a / 150); te.append(b_ / 150)
    ax.plot(ns, tr, c=col, ls=ls, marker='o', ms=3, mfc='none', label='train, degree %d' % d); ax.plot(ns, te, c=col, ls=ls, marker='s', ms=3, label='test, degree %d' % d)
    print('F6 degree', d, 'train', np.round(tr, 3), 'test', np.round(te, 3))
ax.axhline(sg**2, c='k', ls=':'); ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel('training set size $n$'); ax.set_ylabel('mean squared error'); ax.legend(fontsize=8)
fs.save(fig, 'ch33_learncurve')

# ---- Fig 7: ridge vs lasso
from sklearn.linear_model import lasso_path
fig, axs = plt.subplots(1, 3, figsize=(8.4, 2.9)); z = np.linspace(-3, 3, 400); lam = 1.0
axs[0].plot(z, z, 'k:', label='least squares'); axs[0].plot(z, z / (1 + lam), 'r--', label='ridge'); axs[0].plot(z, np.sign(z) * np.maximum(np.abs(z) - lam / 2, 0), 'b-', label='lasso (soft threshold)')
axs[0].set_xlabel('least-squares estimate $z$'); axs[0].set_ylabel('penalised estimate'); axs[0].legend(fontsize=7)
n, p = 80, 8; Xd = rng.standard_normal((n, p)); Xd[:, 1] = 0.6 * Xd[:, 0] + 0.8 * Xd[:, 1]
bt = np.array([3, 0, 0, 1.5, 0, 0, 0.5, 0]); yy = Xd @ bt + rng.standard_normal(n)
alphas, coefs, _ = lasso_path(Xd, yy, n_alphas=60)
for j in range(p): axs[1].plot(alphas, coefs[j], c='k' if bt[j] else '0.6', ls='-' if bt[j] else '--')
axs[1].set_xscale('log'); axs[1].invert_xaxis(); axs[1].set_xlabel('lasso penalty $\\alpha$'); axs[1].set_ylabel('coefficient $\\beta_j$')
lams = np.logspace(-2, 4, 60)
for j in range(p):
    cr = np.array([np.linalg.solve(Xd.T @ Xd + l * np.eye(p), Xd.T @ yy)[j] for l in lams]); axs[2].plot(lams, cr, c='k' if bt[j] else '0.6', ls='-' if bt[j] else '--')
axs[2].set_xscale('log'); axs[2].invert_xaxis(); axs[2].set_xlabel('ridge penalty $\\lambda$'); axs[2].set_ylabel('coefficient $\\beta_j$')
order = [int(np.argmax(np.abs(coefs[j]) > 0)) for j in range(p)]
print('F7 lasso entry index (0=first alpha) per variable', order)
for a in (0.1, 0.5):
    jj = np.argmin(abs(alphas - a)); print('F7 alpha', alphas[jj], 'nonzero', np.sum(coefs[:, jj] != 0), np.round(coefs[:, jj], 2))
print('F7 OLS', np.round(np.linalg.lstsq(Xd, yy, rcond=None)[0], 2))
fig.tight_layout(); fs.save(fig, 'ch33_lasso', params=dict(n=n, p=p))

# ---- Fig 8: cross-validation for ridge
n = 40; xs = rng.uniform(0, 1, n); ys = ftrue(xs) + sg * rng.standard_normal(n); D = 12
Xf = design(xs, D); lams = np.logspace(-6, 1, 40); K = 5; idx = rng.permutation(n); folds = np.array_split(idx, K)
def rfit(Xa, ya, l): return np.linalg.solve(Xa.T @ Xa + l * np.eye(Xa.shape[1]), Xa.T @ ya)
cv = np.zeros((len(lams), K)); trn = []; tst = []
for i, l in enumerate(lams):
    for k, f in enumerate(folds):
        m = np.setdiff1d(idx, f); w = rfit(Xf[m], ys[m], l); cv[i, k] = np.mean((Xf[f] @ w - ys[f])**2)
    w = rfit(Xf, ys, l); trn.append(np.mean((Xf @ w - ys)**2)); tst.append(np.mean((design(xt, D) @ w - ftrue(xt))**2) + sg**2)
mcv = cv.mean(1); se = cv.std(1, ddof=1) / np.sqrt(K); i0 = np.argmin(mcv); i1 = np.max(np.where(mcv <= mcv[i0] + se[i0])[0])
print('F8 lam_min %.2e cv %.4f  lam_1se %.2e cv %.4f  true test at min %.4f at 1se %.4f  at lam=1e-6: cv %.4f test %.4f' % (lams[i0], mcv[i0], lams[i1], mcv[i1], tst[i0], tst[i1], mcv[0], tst[0]))
fig, ax = plt.subplots(); ax.errorbar(lams, mcv, se, c='k', capsize=2, label='5-fold CV error $\\pm$ s.e.')
ax.plot(lams, trn, 'b-.', label='training error'); ax.plot(lams, tst, 'r--', label='true test error')
ax.axvline(lams[i0], c='k', ls=':'); ax.axvline(lams[i1], c='g', ls=':'); ax.set_xscale('log'); ax.set_yscale('log'); ax.set_ylim(0.05, 3); ax.set_xlabel('ridge penalty $\\lambda$'); ax.set_ylabel('mean squared error'); ax.legend(fontsize=8, loc='upper right')
fs.save(fig, 'ch33_cv', params=dict(n=n, K=K, degree=D))

# ---- Fig 9: OLS log law
rng9 = np.random.default_rng(9); n = 25; yp = np.sort(rng9.uniform(30, 300, n)); kap, B0, sg = 0.41, 5.2, 0.15
def gen(): return 1 / kap * np.log(yp) + B0 + sg * rng9.standard_normal(n)
Xl = np.c_[np.log(yp), np.ones(n)]; Up = gen(); bh = np.linalg.lstsq(Xl, Up, rcond=None)[0]
res_ = Up - Xl @ bh; s2 = res_ @ res_ / (n - 2); Cb = s2 * np.linalg.inv(Xl.T @ Xl); se_ = np.sqrt(np.diag(Cb))
print('F9 slope %.3f +- %.3f (1/kappa true %.3f) B %.3f +- %.3f; kappa %.4f; corr(slope,B) %.3f' % (bh[0], se_[0], 1 / kap, bh[1], se_[1], 1 / bh[0], Cb[0, 1] / se_[0] / se_[1]))
sim = np.array([np.linalg.lstsq(Xl, gen(), rcond=None)[0] for _ in range(2000)])
print('F9 sim std', sim.std(0), 'corr', np.corrcoef(sim.T)[0, 1], 'theory std', sg * np.sqrt(np.diag(np.linalg.inv(Xl.T @ Xl))))
fig, axs = plt.subplots(1, 2, figsize=(7, 3.1)); gg = np.logspace(np.log10(30), np.log10(300), 100); Xg = np.c_[np.log(gg), np.ones(100)]
sd = np.sqrt(np.einsum('ij,jk,ik->i', Xg, Cb, Xg)); axs[0].semilogx(yp, Up, 'o', mfc='none', c='b', label='data'); axs[0].semilogx(gg, Xg @ bh, 'r--', label='OLS fit')
axs[0].fill_between(gg, Xg @ bh - 1.96 * sd, Xg @ bh + 1.96 * sd, color='r', alpha=0.2, lw=0, label='95% band for the mean'); axs[0].set_xlabel('$y^+$'); axs[0].set_ylabel('$U^+$'); axs[0].legend(fontsize=8, loc='lower right')
axs[1].plot(sim[:, 0], sim[:, 1], '.', c='0.6', ms=2); axs[1].plot(bh[0], bh[1], 'r*', ms=9); axs[1].plot(1 / kap, B0, 'k+', ms=10)
axs[1].set_xlabel('slope estimate $\\hat\\beta_1=1/\\hat\\kappa$'); axs[1].set_ylabel('intercept estimate $\\hat B$')
fig.tight_layout(); fs.save(fig, 'ch33_loglaw', params=dict(n=n, kappa=kap, B=B0, sigma=sg))

# ---- Fig 10: MAP / posterior
xs = np.array([-1.0, -0.6, -0.2, 0.3, 0.7, 1.0]); a0, b0 = 0.3, 1.0; sg = 0.5; ys = a0 + b0 * xs + sg * rng.standard_normal(6); tau = 1.0
Xb = np.c_[np.ones(6), xs]; A = Xb.T @ Xb / sg**2 + np.eye(2) / tau**2; Cp = np.linalg.inv(A); mp = Cp @ Xb.T @ ys / sg**2
mle = np.linalg.lstsq(Xb, ys, rcond=None)[0]; lam = sg**2 / tau**2; rid = np.linalg.solve(Xb.T @ Xb + lam * np.eye(2), Xb.T @ ys)
print('F10 MLE', mle, 'MAP', mp, 'ridge(lam=%.2f)' % lam, rid, 'post cov', Cp.tolist())
fig, axs = plt.subplots(1, 2, figsize=(7, 3.1)); ga, gb = np.meshgrid(np.linspace(-1.2, 1.8, 200), np.linspace(-0.6, 2.4, 200)); W = np.c_[ga.ravel(), gb.ravel()]
def gaussc(W, m, C): d = W - m; return np.exp(-0.5 * np.einsum('ij,jk,ik->i', d, np.linalg.inv(C), d)).reshape(ga.shape)
lik = np.exp(-0.5 * np.sum((ys[None] - W @ Xb.T)**2, 1) / sg**2).reshape(ga.shape)
axs[0].contour(ga, gb, gaussc(W, np.zeros(2), tau**2 * np.eye(2)), levels=[0.3, 0.7], colors='c', linestyles=':'); axs[0].contour(ga, gb, lik / lik.max(), levels=[0.3, 0.7], colors='r', linestyles='--'); axs[0].contour(ga, gb, gaussc(W, mp, Cp), levels=[0.3, 0.7], colors='k')
axs[0].plot(*mle, 'r^', label='MLE'); axs[0].plot(*mp, 'ks', label='MAP'); axs[0].plot(0, 0, 'cx', label='prior mean'); axs[0].set_xlabel('intercept $a$'); axs[0].set_ylabel('slope $b$'); axs[0].legend(fontsize=8, loc='lower right')
xx = np.linspace(-1.3, 1.3, 50); axs[1].plot(xs, ys, 'o', mfc='none', c='b')
for w in rng.multivariate_normal(mp, Cp, 25): axs[1].plot(xx, w[0] + w[1] * xx, c='0.7', lw=0.6)
axs[1].plot(xx, mp[0] + mp[1] * xx, 'k-', label='MAP line'); axs[1].plot(xx, mle[0] + mle[1] * xx, 'r--', label='least squares'); axs[1].set_xlabel('$x$'); axs[1].set_ylabel('$y$'); axs[1].legend(fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch33_map', params=dict(sigma=sg, tau=tau))

# ---- Fig 11: logistic regression Newton vs GD
m = 200; Xc = np.r_[rng.multivariate_normal([-1, -0.5], [[1, 0.4], [0.4, 1]], m), rng.multivariate_normal([1.2, 0.8], [[1, 0.4], [0.4, 1]], m)]; yc = np.r_[np.zeros(m), np.ones(m)]
Z = np.c_[np.ones(2 * m), Xc]; sig_ = lambda t: 1 / (1 + np.exp(-t)); nll = lambda w: -np.mean(yc * np.log(sig_(Z @ w)) + (1 - yc) * np.log(1 - sig_(Z @ w)))
w = np.zeros(3); hn = [nll(w)]
for it in range(8):
    pr = sig_(Z @ w); g = Z.T @ (pr - yc); H = Z.T @ (Z * (pr * (1 - pr))[:, None]); w = w - np.linalg.solve(H, g); hn.append(nll(w))
wn = w.copy(); wg = np.zeros(3); hg = [nll(wg)]
for it in range(200): wg = wg - 0.5 * Z.T @ (sig_(Z @ wg) - yc) / len(yc); hg.append(nll(wg))
from sklearn.linear_model import LogisticRegression
sk = LogisticRegression(C=1e8, max_iter=5000).fit(Xc, yc)
print('F11 Newton w', np.round(wn, 4), 'sk', np.round(np.r_[sk.intercept_, sk.coef_[0]], 4), 'nll', np.round(hn, 5), 'GD200 nll %.5f' % hg[-1], 'acc', np.mean((sig_(Z @ wn) > .5) == yc))
fig, axs = plt.subplots(1, 2, figsize=(7, 3.1)); g1, g2 = np.meshgrid(np.linspace(-4, 4, 200), np.linspace(-3.5, 4, 200)); Pg = sig_(wn[0] + wn[1] * g1 + wn[2] * g2)
axs[0].plot(*Xc[yc == 0].T, 'o', mfc='none', c='b', ms=3, label='laminar ($y=0$)'); axs[0].plot(*Xc[yc == 1].T, '+', c='r', ms=4, label='turbulent ($y=1$)')
cs = axs[0].contour(g1, g2, Pg, levels=[0.1, 0.5, 0.9], colors='k', linestyles=['--', '-', '--']); axs[0].clabel(cs, fmt='%.1f', fontsize=7)
axs[0].set_xlabel('feature $x_1$'); axs[0].set_ylabel('feature $x_2$'); axs[0].legend(fontsize=7, loc='upper left')
axs[1].semilogy(range(len(hn)), np.array(hn) - hn[-1] + 1e-16, 'k-o', ms=3, label='Newton / IRLS'); axs[1].semilogy(range(0, 9), np.array(hg[:9]) - hn[-1], 'r--s', ms=3, label='gradient descent, step $0.5$')
axs[1].set_xlabel('iteration'); axs[1].set_ylabel('excess mean log-loss'); axs[1].legend(fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch33_logistic', params=dict(m=m))

# ---- Fig 12: SVM
from sklearn.svm import SVC
Xs = np.r_[rng.multivariate_normal([-1.2, 0], 0.6 * np.eye(2), 40), rng.multivariate_normal([1.2, 0.3], 0.6 * np.eye(2), 40)]; ys_ = np.r_[-np.ones(40), np.ones(40)]
fig, axs = plt.subplots(1, 2, figsize=(7, 3.2)); g1, g2 = np.meshgrid(np.linspace(-3.5, 3.5, 200), np.linspace(-2.5, 3, 200))
for ax, C in zip(axs, (0.05, 100)):
    sv = SVC(kernel='linear', C=C).fit(Xs, ys_); w_ = sv.coef_[0]; b_ = sv.intercept_[0]; dfun = sv.decision_function(np.c_[g1.ravel(), g2.ravel()]).reshape(g1.shape)
    ax.plot(*Xs[ys_ < 0].T, 'o', mfc='none', c='b', ms=4); ax.plot(*Xs[ys_ > 0].T, '+', c='r', ms=5)
    ax.contour(g1, g2, dfun, levels=[-1, 0, 1], colors='k', linestyles=['--', '-', '--']); ax.plot(*sv.support_vectors_.T, 's', mfc='none', c='g', ms=8)
    ax.set_xlabel('$x_1$'); ax.set_ylabel('$x_2$'); ax.text(0.03, 0.04, '$C=%g$: %d support vectors, margin $2/\\|w\\|=%.2f$' % (C, len(sv.support_), 2 / np.linalg.norm(w_)), transform=ax.transAxes, fontsize=7, bbox=dict(fc='w', ec='none', alpha=0.8))
    print('F12 C', C, 'nSV', len(sv.support_), 'margin %.3f' % (2 / np.linalg.norm(w_)), 'train acc', sv.score(Xs, ys_), 'hinge', np.mean(np.maximum(0, 1 - ys_ * sv.decision_function(Xs))))
fig.tight_layout(); fs.save(fig, 'ch33_svm', params=dict(n=80))

# ---- Fig 13: kernels
from sklearn.kernel_ridge import KernelRidge
from sklearn.datasets import make_circles
xs = np.sort(rng.uniform(0, 1, 30)); ys = ftrue(xs) + 0.25 * rng.standard_normal(30); xg = np.linspace(0, 1, 300)
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.1)); axs[0].plot(xs, ys, 'o', mfc='none', c='b'); axs[0].plot(xg, ftrue(xg), 'k-', lw=0.8, label='truth')
for (ell, c, ls), lam_ in zip(((0.03, 'r', '--'), (0.15, 'g', '-'), (1.0, 'm', '-.')), (1e-2,) * 3):
    kr = KernelRidge(kernel='rbf', gamma=1 / (2 * ell**2), alpha=lam_).fit(xs[:, None], ys); axs[0].plot(xg, kr.predict(xg[:, None]), c=c, ls=ls, label='$\\ell=%g$' % ell)
    print('F13 ell', ell, 'train mse %.4f test mse %.4f' % (np.mean((kr.predict(xs[:, None]) - ys)**2), np.mean((kr.predict(xg[:, None]) - ftrue(xg))**2)))
axs[0].set_ylim(-2, 2); axs[0].set_xlabel('$x$'); axs[0].set_ylabel('kernel ridge fit'); axs[0].legend(fontsize=7)
Xk, yk = make_circles(300, noise=0.08, factor=0.45, random_state=1); Xkt, ykt = make_circles(2000, noise=0.08, factor=0.45, random_state=2)
lin = SVC(kernel='linear').fit(Xk, yk); rbf = SVC(kernel='rbf', gamma=2, C=10).fit(Xk, yk)
print('F13 circles linear test acc %.3f rbf %.3f' % (lin.score(Xkt, ykt), rbf.score(Xkt, ykt)))
g1, g2 = np.meshgrid(np.linspace(-1.6, 1.6, 200), np.linspace(-1.6, 1.6, 200)); axs[1].contourf(g1, g2, rbf.predict(np.c_[g1.ravel(), g2.ravel()]).reshape(g1.shape), levels=[-.5, .5, 1.5], colors=['#cfe0ff', '#ffd6d6'])
axs[1].plot(*Xk[yk == 0].T, 'o', mfc='none', c='b', ms=3); axs[1].plot(*Xk[yk == 1].T, '+', c='r', ms=4); axs[1].set_xlabel('$x_1$'); axs[1].set_ylabel('$x_2$'); axs[1].set_aspect('equal')
fig.tight_layout(); fs.save(fig, 'ch33_kernel', params=dict(n=30))
xa = np.array([1., 2.]); xb = np.array([3., -1.])
phi = lambda v: np.array([1, np.sqrt(2) * v[0], np.sqrt(2) * v[1], v[0]**2, np.sqrt(2) * v[0] * v[1], v[1]**2])
print('F13 kernel trick: (x.z+1)^2 = %.6f ; phi.phi = %.6f' % ((xa @ xb + 1)**2, phi(xa) @ phi(xb)))
