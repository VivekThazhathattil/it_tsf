"""ch33 figures, part B: trees, ensembles, kNN, naive Bayes, clustering, POD, GMM, t-SNE."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs, warnings; warnings.filterwarnings('ignore')
from figstyle import plt
from scipy.stats import norm
rng = np.random.default_rng(34)
def ell(ax, m, C, col, ls='-', ns=(1, 2)):
    w, v = np.linalg.eigh(C); th = np.linspace(0, 2 * np.pi, 100)
    for k in ns: ax.plot(*(m[:, None] + v @ (k * np.sqrt(w)[:, None] * np.array([np.cos(th), np.sin(th)]))), c=col, ls=ls, lw=1)

# ---- Fig 14: tree
from sklearn.tree import DecisionTreeClassifier, export_text
xs1 = np.array([1.0, 1.4, 2.1, 2.5, 3.0, 3.4, 4.2, 4.6, 5.1, 5.5, 6.2, 6.8]); ys1 = np.array([0, 0, 0, 0, 1, 0, 1, 1, 1, 0, 1, 1])
gini = lambda p: 2 * p * (1 - p); ent = lambda p: 0 if p in (0, 1) else -(p * np.log2(p) + (1 - p) * np.log2(1 - p))
print('F14 parent: n=12 p=%.3f gini %.4f ent %.4f' % (ys1.mean(), gini(ys1.mean()), ent(ys1.mean())))
for th in (2.75, 3.2, 3.7, 4.0, 5.3):
    L = ys1[xs1 < th]; Rr = ys1[xs1 >= th]; gg = len(L) / 12 * gini(L.mean()) + len(Rr) / 12 * gini(Rr.mean()); ee = len(L) / 12 * ent(L.mean()) + len(Rr) / 12 * ent(Rr.mean())
    print('F14 thr %.2f nL=%d pL=%.3f nR=%d pR=%.3f weighted gini %.4f gain %.4f ; weighted ent %.4f IG %.4f' % (th, len(L), L.mean(), len(Rr), Rr.mean(), gg, gini(ys1.mean()) - gg, ee, ent(ys1.mean()) - ee))
Xr = rng.standard_normal((300, 2)); yr = ((Xr[:, 0]**2 + 0.5 * Xr[:, 1]**2 + 0.5 * rng.standard_normal(300)) > 1.5).astype(int)
fig, axs = plt.subplots(1, 3, figsize=(8.6, 2.9)); p = np.linspace(0.001, 0.999, 300)
axs[0].plot(p, gini(p), 'k-', label='Gini $2p(1-p)$'); axs[0].plot(p, [ent(q) for q in p], 'r--', label='entropy (bits)'); axs[0].set_xlabel('class fraction $p$'); axs[0].set_ylabel('impurity'); axs[0].legend(fontsize=8)
g1, g2 = np.meshgrid(np.linspace(-3, 3, 200), np.linspace(-3, 3, 200))
for ax, dp in zip(axs[1:], (2, 6)):
    tr = DecisionTreeClassifier(max_depth=dp, random_state=0).fit(Xr, yr); ax.contourf(g1, g2, tr.predict(np.c_[g1.ravel(), g2.ravel()]).reshape(g1.shape), levels=[-.5, .5, 1.5], colors=['#cfe0ff', '#ffd6d6'])
    ax.plot(*Xr[yr == 0].T, 'o', mfc='none', c='b', ms=2.5); ax.plot(*Xr[yr == 1].T, '+', c='r', ms=3.5); ax.set_xlabel('$x_1$'); ax.set_ylabel('$x_2$'); ax.set_xlim(-3, 3); ax.set_ylim(-3, 3)
    print('F14 depth', dp, 'train acc', tr.score(Xr, yr), 'leaves', tr.get_n_leaves())
fig.tight_layout(); fs.save(fig, 'ch33_tree')

# ---- Fig 15: random forest
from sklearn.ensemble import RandomForestRegressor, BaggingRegressor
from sklearn.datasets import make_friedman1
Xa, ya = make_friedman1(300, noise=1.0, random_state=0); Xb, yb = make_friedman1(3000, noise=0.0, random_state=1)
Bs = [1, 2, 3, 5, 10, 20, 50, 100, 200, 400]; res = {}
for mf in (1.0, 0.33):
    errs = []
    for B in Bs:
        rf = RandomForestRegressor(n_estimators=B, max_features=mf, random_state=0, n_jobs=-1).fit(Xa, ya); errs.append(np.mean((rf.predict(Xb) - yb)**2))
    res[mf] = errs
for mf in (1.0, 0.33):
    rf = RandomForestRegressor(n_estimators=300, max_features=mf, random_state=0, oob_score=True, n_jobs=-1).fit(Xa, ya)
    P = np.array([t.predict(Xb) for t in rf.estimators_]); s2 = P.var(0, ddof=1).mean(); v10 = P.reshape(30, 10, -1).mean(1).var(0, ddof=1).mean(); rho = (v10 - s2 / 10) / (s2 * 0.9); print('F15 v10', v10)
    m1 = np.mean((P[0] - yb)**2); print('F15 mf', mf, 'single-tree MSE avg %.3f' % np.mean([np.mean((P[i] - yb)**2) for i in range(60)]), 'forest MSE %.3f' % np.mean((P.mean(0) - yb)**2), 'rho %.3f' % rho, 'tree var %.3f' % s2, 'OOB R2 %.3f' % rf.oob_score_,
          'test R2 %.3f' % (1 - np.mean((P.mean(0) - yb)**2) / yb.var()), 'noise-free target var %.2f' % yb.var())
    res[('rho', mf)] = (rho, s2)
print('F15 MSE vs B', {mf: np.round(res[mf], 2).tolist() for mf in (1.0, 0.33)})
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.1)); axs[0].semilogx(Bs, res[1.0], 'k-o', ms=3, label='bagging (all 10 features per split)'); axs[0].semilogx(Bs, res[0.33], 'r--s', ms=3, label='random forest (1/3 of features)')
axs[0].set_xlabel('number of trees $B$'); axs[0].set_ylabel('test mean squared error'); axs[0].legend(fontsize=7)
s2a, s2b = res[('rho', 1.0)][1], res[('rho', 0.33)][1]; Bg = np.arange(1, 401)
for mf, s2m, c, ls, mk in ((1.0, s2a, 'k', '-', 'o'), (0.33, s2b, 'r', '--', 's')):
    inf = res[mf][-1] - s2m / 400; axs[1].semilogx(Bs, res[mf], c=c, ls='none', marker=mk, ms=3, mfc='none'); axs[1].semilogx(Bg, inf + s2m / Bg, c=c, ls=ls, label='$%.2f+%.2f/B$' % (inf, s2m))
    print('F15 floor', mf, round(inf, 3), 's2', round(s2m, 3), 'pred B=10', round(inf + s2m / 10, 3), 'pred B=100', round(inf + s2m / 100, 3))
axs[1].set_xlabel('number of trees $B$'); axs[1].set_ylabel('test mean squared error'); axs[1].legend(fontsize=7, title='$\\mathrm{MSE}_\\infty+\\sigma_T^2/B$', title_fontsize=7)
fig.tight_layout(); fs.save(fig, 'ch33_forest')

# ---- Fig 16: boosting
from sklearn.ensemble import GradientBoostingRegressor
xs = np.sort(rng.uniform(0, 1, 100)); ysb = np.sin(2 * np.pi * xs) + 0.3 * rng.standard_normal(100); xg = np.linspace(0, 1, 400); xtt = rng.uniform(0, 1, 2000); ytt = np.sin(2 * np.pi * xtt) + 0.3 * rng.standard_normal(2000)
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.1)); 
for lr, col, ls in ((1.0, 'r', '--'), (0.1, 'b', '-')):
    gb = GradientBoostingRegressor(n_estimators=500, learning_rate=lr, max_depth=1, random_state=0).fit(xs[:, None], ysb)
    tr = [np.mean((p - ysb)**2) for p in gb.staged_predict(xs[:, None])]; te = [np.mean((p - ytt)**2) for p in gb.staged_predict(xtt[:, None])]
    axs[0].semilogx(range(1, 501), tr, c=col, ls=ls, lw=1, label='train, rate %g' % lr); axs[0].semilogx(range(1, 501), te, c=col, ls=ls, lw=2, label='test, rate %g' % lr)
    print('F16 lr', lr, 'min test %.4f at stage %d; test at 500 %.4f; train at 500 %.4f' % (min(te), np.argmin(te) + 1, te[-1], tr[-1]), 'train@1 %.3f @10 %.3f @100 %.3f' % (tr[0], tr[9], tr[99]))
axs[0].axhline(0.09, c='k', ls=':'); axs[0].set_xlabel('boosting stages'); axs[0].set_ylabel('mean squared error'); axs[0].legend(fontsize=7); axs[0].set_ylim(0.05, 0.6)
gb = GradientBoostingRegressor(n_estimators=100, learning_rate=0.1, max_depth=1, random_state=0).fit(xs[:, None], ysb); st = list(gb.staged_predict(xg[:, None]))
axs[1].plot(xs, ysb, 'o', mfc='none', c='0.5', ms=3); 
for k, c, ls in ((1, 'r', '--'), (10, 'b', '-.'), (100, 'k', '-')): axs[1].plot(xg, st[k - 1], c=c, ls=ls, label='%d stumps' % k)
axs[1].set_xlabel('$x$'); axs[1].set_ylabel('boosted prediction'); axs[1].legend(fontsize=7)
fig.tight_layout(); fs.save(fig, 'ch33_boost')
# AdaBoost hand example
xa_ = np.array([1, 2, 3, 4, 5, 6, 7, 8, 9, 10.]); ya_ = np.array([1, 1, 1, -1, -1, -1, 1, 1, 1, -1]); w = np.ones(10) / 10
for rd in range(3):
    best = None
    for th in np.arange(1.5, 10, 1.0):
        for sgn in (1, -1):
            pr = np.where(xa_ < th, sgn, -sgn); e = w[pr != ya_].sum()
            if best is None or e < best[0] - 1e-12: best = (e, th, sgn, pr)
    e, th, sgn, pr = best; al = 0.5 * np.log((1 - e) / e); w = w * np.exp(-al * ya_ * pr); w /= w.sum()
    print('F16 ada round %d thr %.1f sgn %d err %.4f alpha %.4f new weights' % (rd + 1, th, sgn, e, al), np.round(w, 3))

# ---- Fig 17: kNN
from sklearn.neighbors import KNeighborsClassifier
d = 2.0; mu = np.array([d / 2, 0]); 
def sample(n): y = rng.integers(0, 2, n); return rng.standard_normal((n, 2)) + np.where(y[:, None] == 1, mu, -mu), y
Xtest, ytest = sample(20000); Rstar = norm.cdf(-d / 2); eta = lambda X: 1 / (1 + np.exp(-d * X[:, 0])); e_ = eta(Xtest)
print('F17 Bayes error %.4f, 2R*(1-R*) %.4f, asymptotic 1-NN E[2eta(1-eta)] %.4f (MC)' % (Rstar, 2 * Rstar * (1 - Rstar), np.mean(2 * e_ * (1 - e_))))
fig, ax = plt.subplots(); ks = [1, 3, 5, 9, 15, 25, 41, 65, 101, 151]
for n_, col, ls in ((200, 'r', '--'), (5000, 'b', '-')):
    Xt, yt = sample(n_); er = [1 - KNeighborsClassifier(k).fit(Xt, yt).score(Xtest, ytest) for k in ks if k <= n_]; ax.semilogx([k for k in ks if k <= n_], er, c=col, ls=ls, marker='o', ms=3, label='$n=%d$ training points' % n_)
    print('F17 n', n_, np.round(er, 4).tolist())
ax.axhline(Rstar, c='k', ls=':', label='Bayes error $R^*$'); ax.axhline(np.mean(2 * e_ * (1 - e_)), c='g', ls='-.', label='$n\\to\\infty$ limit of 1-NN'); ax.set_xlabel('number of neighbours $k$'); ax.set_ylabel('test error'); ax.legend(fontsize=8)
fs.save(fig, 'ch33_knn')

# ---- Fig 18: naive Bayes double counting
from sklearn.naive_bayes import GaussianNB
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import log_loss
from sklearn.calibration import calibration_curve
def gen(n, c):
    y = rng.integers(0, 2, n); x1 = rng.standard_normal(n) + 0.8 * (2 * y - 1) * 0.5 * 2 / 2; x = x1[:, None] + 0.15 * rng.standard_normal((n, c)); return x, y
Xn, yn = gen(2000, 5); Xnt, ynt = gen(20000, 5)
mods = {'NB, 1 copy': (GaussianNB().fit(Xn[:, :1], yn), slice(0, 1)), 'NB, 5 copies': (GaussianNB().fit(Xn, yn), slice(0, 5)), 'logistic, 5 copies': (LogisticRegression().fit(Xn, yn), slice(0, 5))}
fig, ax = plt.subplots(); ax.plot([0, 1], [0, 1], 'k:', lw=0.8)
for (nm, (m, sl)), c, ls, mk in zip(mods.items(), 'rbk', ('--', '-.', '-'), 'sos'):
    pp = m.predict_proba(Xnt[:, sl])[:, 1]; fr, mp_ = calibration_curve(ynt, pp, n_bins=10, strategy='quantile'); ax.plot(mp_, fr, c=c, ls=ls, marker=mk, ms=3, label=nm)
    print('F18', nm, 'acc %.4f logloss %.4f' % (np.mean((pp > .5) == ynt), log_loss(ynt, pp)), 'mean |p-0.5|*... frac with p<0.05 or >0.95: %.3f' % np.mean((pp < .05) | (pp > .95)))
ax.set_xlabel('predicted probability'); ax.set_ylabel('observed frequency of class 1'); ax.legend(fontsize=8)
fs.save(fig, 'ch33_nb')

# ---- Fig 19: comparison of classifiers
from sklearn.datasets import make_moons
from sklearn.svm import SVC
from sklearn.ensemble import RandomForestClassifier, GradientBoostingClassifier
Xm, ym = make_moons(400, noise=0.3, random_state=3); Xmt, ymt = make_moons(5000, noise=0.3, random_state=4)
clfs = [('logistic', LogisticRegression()), ('SVM, RBF kernel', SVC(gamma=1.5, C=3)), ('tree, depth 6', DecisionTreeClassifier(max_depth=6, random_state=0)), ('random forest', RandomForestClassifier(200, random_state=0)), ('gradient boosting', GradientBoostingClassifier(random_state=0)), ('15-NN', KNeighborsClassifier(15))]
fig, axs = plt.subplots(2, 3, figsize=(7.6, 5.0)); g1, g2 = np.meshgrid(np.linspace(-2, 3, 160), np.linspace(-1.6, 2.2, 160))
for ax, (nm, c) in zip(axs.ravel(), clfs):
    c.fit(Xm, ym); ax.contourf(g1, g2, c.predict(np.c_[g1.ravel(), g2.ravel()]).reshape(g1.shape), levels=[-.5, .5, 1.5], colors=['#cfe0ff', '#ffd6d6'])
    ax.plot(*Xm[ym == 0].T, 'o', mfc='none', c='b', ms=2); ax.plot(*Xm[ym == 1].T, '+', c='r', ms=3)
    ax.text(0.04, 0.04, '%s\ntrain %.3f, test %.3f' % (nm, c.score(Xm, ym), c.score(Xmt, ymt)), transform=ax.transAxes, fontsize=7, bbox=dict(fc='w', ec='none', alpha=0.85))
    print('F19', nm, 'train %.3f test %.3f' % (c.score(Xm, ym), c.score(Xmt, ymt)))
    ax.set_xlabel('$x_1$'); ax.set_ylabel('$x_2$')
fig.tight_layout(); fs.save(fig, 'ch33_compare')
# Bayes error of moons noise .3 estimated by large-KNN
print('F19 15-NN on 5000 train/5000 test (proxy for Bayes): %.3f' % KNeighborsClassifier(40).fit(*make_moons(20000, noise=0.3, random_state=9)).score(Xmt, ymt))

# ---- Fig 20: k-means on Lorenz
from scipy.integrate import solve_ivp
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score
sol = solve_ivp(lambda t, s: [10 * (s[1] - s[0]), s[0] * (28 - s[2]) - s[1], s[0] * s[1] - 8 / 3 * s[2]], [0, 220], [1, 1, 1], t_eval=np.arange(20, 220, 0.02), rtol=1e-9, atol=1e-11); L = sol.y.T
inert = []; sil = []; ks = range(1, 9)
for k in ks:
    km = KMeans(k, n_init=10, random_state=0).fit(L); inert.append(km.inertia_)
    if k > 1: sil.append(silhouette_score(L, km.labels_, sample_size=3000, random_state=0))
km2 = KMeans(2, n_init=10, random_state=0).fit(L); lab = km2.labels_; agree = max(np.mean(lab == (L[:, 0] > 0)), np.mean(lab != (L[:, 0] > 0)))
print('F20 N', len(L), 'inertia', np.round(inert, 0).tolist(), 'silhouette k=2..8', np.round(sil, 3).tolist(), 'agreement with sign(x) %.3f' % agree, 'centroids', np.round(km2.cluster_centers_, 2).tolist(), 'inertia1/2 %.3f' % (inert[0] / inert[1]))
fig, axs = plt.subplots(1, 3, figsize=(8.6, 2.9)); 
axs[0].scatter(L[:, 0], L[:, 2], c=np.where(lab == lab[0], 0, 1), cmap='coolwarm', s=1); axs[0].plot(*km2.cluster_centers_[:, [0, 2]].T, 'k*', ms=10); axs[0].set_xlabel('$x$'); axs[0].set_ylabel('$z$')
axs[1].plot(list(ks), np.array(inert) / inert[0], 'k-o', ms=3); axs[1].set_xlabel('number of clusters $k$'); axs[1].set_ylabel('inertia / inertia at $k=1$')
axs[2].plot(range(2, 9), sil, 'r--s', ms=3); axs[2].set_xlabel('number of clusters $k$'); axs[2].set_ylabel('mean silhouette')
fig.tight_layout(); fs.save(fig, 'ch33_kmeans')

# ---- Fig 21: POD
Nx, Nt = 128, 240; xg = np.linspace(0, 2 * np.pi, Nx, endpoint=False); t = np.arange(Nt) * 0.05 * 2 * np.pi / 2.0 * 0.5
env = np.exp(-0.5 * ((xg - np.pi) / 1.0)**2); w0 = 2.0 * np.pi * 0.5
ph1 = env * np.cos(3 * xg); ph2 = env * np.sin(3 * xg)
dat = np.zeros((Nx, Nt))
for j, tj in enumerate(t):
    dat[:, j] = 1.0 * (np.cos(w0 * tj) * ph1 - np.sin(w0 * tj) * ph2) + 0.25 * (np.cos(2 * w0 * tj + 0.7) * env * np.cos(6 * xg)) + 0.08 * rng.standard_normal(Nx)
dm = dat - dat.mean(1, keepdims=True); U, S, Vt = np.linalg.svd(dm, full_matrices=False); lam = S**2 / Nt; frac = lam / lam.sum()
print('F21 energy fractions', np.round(frac[:8], 4).tolist(), 'cum2 %.4f' % frac[:2].sum(), 'total var %.4f' % lam.sum())
errs = []
for r in (1, 2, 3, 4, 6):
    rec = U[:, :r] @ np.diag(S[:r]) @ Vt[:r]; errs.append((r, np.mean(np.sum((dm - rec)**2, 0)), lam[r:].sum()))
print('F21 reconstruction error vs discarded eigenvalues', [(r, round(a, 6), round(b, 6)) for r, a, b in errs])
Cc = dm @ dm.T / Nt; ev = np.linalg.eigvalsh(Cc)[::-1]; print('F21 eig of covariance == lam:', np.allclose(ev[:6], lam[:6]))
a_ = (S[:, None] * Vt)
fig, axs = plt.subplots(1, 3, figsize=(8.6, 2.8)); axs[0].semilogy(range(1, 21), lam[:20], 'ko', ms=3); axs[0].set_xlabel('mode index $j$'); axs[0].set_ylabel('POD eigenvalue $\\lambda_j$')
for j, (c, ls) in enumerate((('k', '-'), ('r', '--'), ('b', '-.'))): axs[1].plot(xg, U[:, j] * np.sign(U[np.argmax(abs(U[:, j])), j]), c=c, ls=ls, label='POD mode %d' % (j + 1))
axs[1].set_xlabel('$x$'); axs[1].set_ylabel('$\\phi_j(x)$'); axs[1].legend(fontsize=7, loc='lower left', ncol=1)
axs[2].plot(a_[0], a_[1], 'k-', lw=0.7); axs[2].set_xlabel('$a_1(t)$'); axs[2].set_ylabel('$a_2(t)$'); axs[2].set_aspect('equal')
fig.tight_layout(); fs.save(fig, 'ch33_pod')

# ---- Fig 22: GMM + EM
def em_gmm(X, K, iters=100, seed=0):
    r_ = np.random.default_rng(seed); n, dd = X.shape; mu = X[r_.choice(n, K, replace=False)]; Sg = np.array([np.cov(X.T) for _ in range(K)]); pi = np.ones(K) / K; ll = []
    for it in range(iters):
        logp = np.array([np.log(pi[k]) + (-0.5 * np.einsum('ij,jk,ik->i', X - mu[k], np.linalg.inv(Sg[k]), X - mu[k]) - 0.5 * np.log(np.linalg.det(2 * np.pi * Sg[k]))) for k in range(K)]).T
        mx = logp.max(1, keepdims=True); lse = mx[:, 0] + np.log(np.exp(logp - mx).sum(1)); ll.append(lse.sum()); R = np.exp(logp - lse[:, None])
        Nk = R.sum(0); pi = Nk / n; mu = (R.T @ X) / Nk[:, None]; Sg = np.array([((R[:, k, None] * (X - mu[k])).T @ (X - mu[k])) / Nk[k] + 1e-6 * np.eye(dd) for k in range(K)])
    return pi, mu, Sg, R, ll
cen = [np.array([0, 0]), np.array([3, 1.0]), np.array([1.0, 3.5])]; cov = [np.array([[1.0, 0.8], [0.8, 1.0]]), np.array([[0.5, 0], [0, 0.5]]), np.array([[0.4, -0.2], [-0.2, 1.0]])]; wts = [0.4, 0.35, 0.25]
lab_t = rng.choice(3, 900, p=wts); Xg = np.array([rng.multivariate_normal(cen[k], cov[k]) for k in lab_t])
pi, mu, Sg, R, ll = em_gmm(Xg, 3, 80, seed=1); bic = []
for K in range(1, 7):
    r_ = em_gmm(Xg, K, 150, seed=2); npar = K * 2 + K * 3 + K - 1; bic.append(-2 * r_[4][-1] + npar * np.log(len(Xg)))
from sklearn.metrics import adjusted_rand_score
kmm = KMeans(3, n_init=10, random_state=0).fit(Xg)
print('F22 pi', np.round(pi, 3).tolist(), 'mu', np.round(mu, 2).tolist(), 'll first/last', round(ll[0], 1), round(ll[-1], 1), 'monotone', bool(np.all(np.diff(ll) > -1e-8)), 'BIC', np.round(bic, 1).tolist(), 'ARI gmm %.3f kmeans %.3f' % (adjusted_rand_score(lab_t, R.argmax(1)), adjusted_rand_score(lab_t, kmm.labels_)))
fig, axs = plt.subplots(1, 3, figsize=(8.8, 2.9)); col = np.array([[0.8, 0, 0], [0, 0, 0.8], [0, 0.6, 0]])
axs[0].scatter(*Xg.T, c=R @ col, s=4)
for k in range(3): ell(axs[0], mu[k], Sg[k], 'k', ns=(1, 2))
axs[0].set_xlabel('$x_1$'); axs[0].set_ylabel('$x_2$'); axs[1].plot(range(1, len(ll) + 1), ll, 'k-'); axs[1].set_xscale('log'); axs[1].set_xlabel('EM iteration'); axs[1].set_ylabel('log-likelihood')
axs[2].plot(range(1, 7), np.array(bic) - min(bic), 'r--o', ms=3); axs[2].set_xlabel('number of components $K$'); axs[2].set_ylabel('BIC minus its minimum')
fig.tight_layout(); fs.save(fig, 'ch33_gmm')
# hand example 1-D
xh = np.array([0.0, 1.0, 2.0, 7.0, 8.0]); mu_ = np.array([1.0, 6.0]); s_ = np.array([1.0, 1.0]); pi_ = np.array([0.5, 0.5])
dens = np.array([pi_[k] * norm.pdf(xh, mu_[k], s_[k]) for k in range(2)]); Rh = dens / dens.sum(0); Nk = Rh.sum(1); mu2 = (Rh @ xh) / Nk; s2h = np.sqrt([(Rh[k] * (xh - mu2[k])**2).sum() / Nk[k] for k in range(2)])
print('F22 hand: resp comp1', np.round(Rh[0], 4).tolist(), 'Nk', np.round(Nk, 4).tolist(), 'mu', np.round(mu2, 4).tolist(), 'sd', np.round(s2h, 4).tolist(), 'pi', np.round(Nk / 5, 4).tolist(), 'll', np.round(np.log(dens.sum(0)).sum(), 4))

# ---- Fig 23: clustering comparison
from sklearn.cluster import DBSCAN, AgglomerativeClustering
from sklearn.mixture import GaussianMixture
from sklearn.datasets import make_blobs
D1 = make_moons(400, noise=0.07, random_state=0); Xb2, yb2 = make_blobs(400, centers=3, random_state=7); Xb2 = Xb2 @ np.array([[0.6, -0.65], [-0.2, 0.9]]); D2 = (Xb2, yb2)
meths = [('k-means', lambda k: KMeans(k, n_init=10, random_state=0)), ('Gaussian mixture', lambda k: GaussianMixture(k, covariance_type='full', n_init=5, random_state=0)), ('DBSCAN', None), ('single linkage', lambda k: AgglomerativeClustering(k, linkage='single'))]
fig, axs = plt.subplots(2, 4, figsize=(8.8, 4.4))
for i, (Xd, yd) in enumerate((D1, D2)):
    k = len(set(yd))
    for j, (nm, mk) in enumerate(meths):
        if nm == 'DBSCAN': lb = DBSCAN(eps=0.2 if i == 0 else 0.6, min_samples=5).fit_predict(Xd)
        else: m = mk(k); lb = m.fit_predict(Xd)
        ari = adjusted_rand_score(yd, lb); print('F23 data', i, nm, 'ARI %.3f' % ari, 'nclusters', len(set(lb)) - (1 if -1 in lb else 0))
        axs[i, j].scatter(*Xd.T, c=lb, cmap='coolwarm', s=3); axs[i, j].set_title('') ; axs[i, j].text(0.03, 0.03, '%s, ARI %.2f' % (nm, ari), transform=axs[i, j].transAxes, fontsize=7, bbox=dict(fc='w', ec='none', alpha=0.85))
        axs[i, j].set_xlabel('$x_1$'); axs[i, j].set_ylabel('$x_2$')
fig.tight_layout(); fs.save(fig, 'ch33_clustercmp')

# ---- Fig 24: PCA vs t-SNE on digits
from sklearn.datasets import load_digits
from sklearn.decomposition import PCA
from sklearn.manifold import TSNE, trustworthiness
dg = load_digits(); Xd, yd = dg.data, dg.target; pca = PCA(2).fit(Xd); Zp = pca.transform(Xd)
print('F24 PCA 2 comps explained %.3f ; trust %.3f' % (pca.explained_variance_ratio_.sum(), trustworthiness(Xd, Zp, n_neighbors=10)))
fig, axs = plt.subplots(1, 3, figsize=(8.8, 3.0)); cm = plt.get_cmap('tab10')
axs[0].scatter(*Zp.T, c=yd, cmap='tab10', s=3); axs[0].set_xlabel('PC 1'); axs[0].set_ylabel('PC 2')
for ax, pp in zip(axs[1:], (5, 50)):
    ts = TSNE(2, perplexity=pp, init='pca', random_state=0).fit(Xd); Z = ts.embedding_
    print('F24 tsne perplexity', pp, 'KL %.3f' % ts.kl_divergence_, 'trust %.3f' % trustworthiness(Xd, Z, n_neighbors=10)); ax.scatter(*Z.T, c=yd, cmap='tab10', s=3); ax.set_xlabel('t-SNE 1 (perplexity %d)' % pp); ax.set_ylabel('t-SNE 2')
for dgt in range(10): axs[2].text(*np.median(Z[yd == dgt], 0), str(dgt), fontsize=9, weight='bold')
fig.tight_layout(); fs.save(fig, 'ch33_tsne')
print('done')
