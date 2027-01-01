"""ch33 figures, part C: concentration, PAC/VC, Rademacher, ROC, calibration, leakage."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs, warnings, itertools; warnings.filterwarnings('ignore')
from figstyle import plt
from scipy.stats import norm, binom
from scipy.optimize import linprog
from math import comb, log, sqrt
rng = np.random.default_rng(35)

# ---- Fig 25: concentration
n, p = 100, 0.3; ts = np.linspace(0.02, 0.4, 60); k_ = lambda t: np.ceil(n * (p + t) - 1e-9)
exact = np.array([binom.sf(np.ceil(n * (p + t)) - 1, n, p) for t in ts])
markov = np.minimum(1, p / (p + ts)); cheb = np.minimum(1, p * (1 - p) / (n * ts**2)); hoef = np.exp(-2 * n * ts**2)
kl = lambda a, b: a * np.log(a / b) + (1 - a) * np.log((1 - a) / (1 - b)); chern = np.exp(-n * kl(p + ts, p))
tt = 0.1; print('F25 n=100 p=0.3 t=0.1: exact P(mean>=0.4)=%.5f Markov %.3f Chebyshev %.3f Hoeffding %.4f Chernoff-KL %.4f' % (binom.sf(np.ceil(n * (p + tt)) - 1, n, p), p / (p + tt), p * (1 - p) / (n * tt**2), np.exp(-2 * n * tt**2), np.exp(-n * kl(p + tt, p))))
fig, ax = plt.subplots(); ax.semilogy(ts, exact, 'k-', label='exact binomial tail'); ax.semilogy(ts, markov, 'c:', label='Markov'); ax.semilogy(ts, cheb, 'm-.', label='Chebyshev')
ax.semilogy(ts, hoef, 'r--', label='Hoeffding $e^{-2nt^2}$'); ax.semilogy(ts, chern, 'b-', lw=0.9, label='Chernoff (relative entropy)'); ax.set_ylim(1e-12, 2); ax.set_xlabel('deviation $t$'); ax.set_ylabel('$\\Pr[\\bar X\\geq p+t]$'); ax.legend(fontsize=8, loc='lower left')
fs.save(fig, 'ch33_conc', params=dict(n=n, p=p))

# ---- Fig 26: VC / growth function
def separable(P, lab):
    A = -(lab[:, None] * np.c_[P, np.ones(len(P))]); r = linprog(np.zeros(3), A_ub=A, b_ub=-np.ones(len(P)), bounds=[(None, None)] * 3, method='highs'); return r.status == 0
growth = []
for m in range(1, 9):
    cnt = []
    for rep in range(3):
        P = rng.standard_normal((m, 2)); c = 0
        for lab in itertools.product([-1, 1], repeat=m): c += separable(P, np.array(lab, float))
        cnt.append(c)
    growth.append(cnt)
cover = lambda m: 2 * sum(comb(m - 1, i) for i in range(3)); sauer = lambda m, d=3: sum(comb(m, i) for i in range(d + 1))
print('F26 growth (3 samples)', growth); print('F26 Cover formula', [cover(m) for m in range(1, 9)], 'Sauer', [sauer(m) for m in range(1, 9)])
ms = np.arange(1, 9); fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.1)); axs[0].semilogy(ms, 2.0**ms, 'k:', label='$2^m$ (all labellings)'); axs[0].semilogy(ms, [np.mean(g) for g in growth], 'ro', mfc='none', label='counted by linear programming')
axs[0].semilogy(ms, [cover(m) for m in ms], 'b-', lw=0.9, label="Cover's counting formula"); axs[0].semilogy(ms, [sauer(m) for m in ms], 'g--', label='Sauer bound, $d_{VC}=3$'); axs[0].set_xlabel('number of points $m$'); axs[0].set_ylabel('dichotomies by half-planes'); axs[0].legend(fontsize=7)
Ns = np.unique(np.logspace(1, 6, 40).astype(int)); 
for d, c, ls in ((3, 'k', '-'), (10, 'r', '--'), (100, 'b', '-.')):
    axs[1].loglog(Ns, [sqrt(8 / N * (log(4 / 0.05) + log(sum(comb(2 * N, i) for i in range(min(d, 2 * N) + 1))))) for N in Ns], c=c, ls=ls, label='$d_{VC}=%d$' % d)
axs[1].axhline(1, c='0.5', ls=':'); axs[1].set_xlabel('training set size $n$'); axs[1].set_ylabel('VC bound on the gap'); axs[1].set_ylim(0.01, 30); axs[1].set_xlim(10, 2e6); axs[1].legend(fontsize=7)
for d in (3, 10, 100):
    f = lambda N: sqrt(8 / N * (log(4 / 0.05) + log(sum(comb(2 * N, i) for i in range(min(d, 2 * N) + 1)))))
    for N in (100, 1000, 10000, 100000): print('F26 VC bound d=%d n=%d: %.3f' % (d, N, f(N)))
fig.tight_layout(); fs.save(fig, 'ch33_vc')

# ---- Fig 27: Rademacher
dd = 20; B = 1.0; fig, ax = plt.subplots(); nsr = [5, 10, 20, 50, 100, 200, 500, 1000, 2000]; emp, jen = [], []
for n in nsr:
    X = rng.standard_normal((n, dd)); X /= np.linalg.norm(X, axis=1, keepdims=True); S = rng.choice([-1, 1], size=(400, n)); emp.append(np.mean(np.linalg.norm(S @ X, axis=1)) * B / n); jen.append(B * np.sqrt(np.sum(X**2)) / n)
print('F27 emp', np.round(emp, 4).tolist(), 'jensen', np.round(jen, 4).tolist(), 'BR/sqrt(n)', np.round(1 / np.sqrt(nsr), 4).tolist())
ax.loglog(nsr, emp, 'ko', mfc='none', label='Monte-Carlo estimate'); ax.loglog(nsr, jen, 'r--', label='$B\\sqrt{\\frac{1}{n^2}\\sum\\|x_i\\|^2}=BR/\\sqrt{n}$'); 
gap = [2 * e + np.sqrt(np.log(1 / 0.05) / (2 * n)) for e, n in zip(emp, nsr)]; ax.loglog(nsr, gap, 'b-.', label='gap bound $2\\mathcal{R}_n+\\sqrt{\\ln(1/\\delta)/(2n)}$')
ax.set_xlabel('sample size $n$'); ax.set_ylabel('Rademacher complexity'); ax.legend(fontsize=8)
fs.save(fig, 'ch33_rademacher', params=dict(d=dd, B=B)); print('F27 gap bound', np.round(gap, 3).tolist())

# ---- Fig 28: ROC/PR
dsep = 2.0; thr = np.linspace(-5, 8, 2000); fpr = norm.sf(thr); tpr = norm.sf(thr - dsep); auc = norm.cdf(dsep / np.sqrt(2))
sn = rng.standard_normal(200000); sp = rng.standard_normal(200000) + dsep; mcauc = np.mean(rng.choice(sp, 100000) > rng.choice(sn, 100000))
print('F28 AUC analytic %.4f MC %.4f' % (auc, mcauc))
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.1)); axs[0].plot(fpr, tpr, 'k-'); axs[0].plot([0, 1], [0, 1], 'k:'); axs[0].set_xlabel('false-positive rate'); axs[0].set_ylabel('true-positive rate'); axs[0].set_aspect('equal')
axs[0].plot(norm.sf(1.0), norm.sf(1.0 - dsep), 'ro'); axs[0].text(0.12, 0.62, 'threshold 1', color='r', fontsize=8)
for pi_, c, ls in ((0.5, 'k', '-'), (0.05, 'r', '--'), (0.005, 'b', '-.')):
    prec = pi_ * tpr / (pi_ * tpr + (1 - pi_) * fpr); axs[1].plot(tpr, prec, c=c, ls=ls, label='prevalence %g' % pi_)
    t80 = dsep - norm.ppf(0.2) * -1; 
    th = dsep + norm.ppf(0.2); f_ = norm.sf(th); print('F28 prev %g: at TPR=0.8 threshold %.3f FPR %.4f precision %.4f' % (pi_, th, f_, pi_ * 0.8 / (pi_ * 0.8 + (1 - pi_) * f_)), ' accuracy of always-negative %.3f' % (1 - pi_))
    th1 = 1.0; f1 = norm.sf(th1); t1 = norm.sf(th1 - dsep); print('F28 prev %g: threshold 1.0 TPR %.4f FPR %.4f precision %.4f accuracy %.4f' % (pi_, t1, f1, pi_ * t1 / (pi_ * t1 + (1 - pi_) * f1), pi_ * t1 + (1 - pi_) * (1 - f1)))
axs[1].set_xlabel('recall (true-positive rate)'); axs[1].set_ylabel('precision'); axs[1].legend(fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch33_roc')

# ---- Fig 29: calibration
from sklearn.datasets import make_classification
from sklearn.naive_bayes import GaussianNB
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.calibration import calibration_curve, CalibratedClassifierCV
from sklearn.metrics import brier_score_loss, log_loss
X, y = make_classification(30000, 20, n_informative=2, n_redundant=2, random_state=42)
Xtr, ytr, Xca, yca, Xte, yte = X[:1000], y[:1000], X[1000:6000], y[1000:6000], X[6000:], y[6000:]
base = {'naive Bayes': GaussianNB(), 'random forest': RandomForestClassifier(200, min_samples_leaf=1, random_state=0, n_jobs=-1), 'logistic': LogisticRegression(max_iter=2000)}
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.1)); st = {'naive Bayes': ('r', '--', 's'), 'random forest': ('b', '-.', '^'), 'logistic': ('k', '-', 'o')}
for nm, m in base.items():
    m.fit(Xtr, ytr); pp = m.predict_proba(Xte)[:, 1]; fr, mpv = calibration_curve(yte, pp, n_bins=10, strategy='quantile'); axs[0].plot(mpv, fr, c=st[nm][0], ls=st[nm][1], marker=st[nm][2], ms=3, label=nm)
    from sklearn.frozen import FrozenEstimator
    cal = CalibratedClassifierCV(FrozenEstimator(m), method='isotonic' if nm == 'random forest' else 'sigmoid').fit(Xca, yca); pc = cal.predict_proba(Xte)[:, 1]; fr2, mp2 = calibration_curve(yte, pc, n_bins=10, strategy='quantile'); axs[1].plot(mp2, fr2, c=st[nm][0], ls=st[nm][1], marker=st[nm][2], ms=3, label=nm)
    print('F29', nm, 'acc %.4f brier %.4f logloss %.4f | calibrated acc %.4f brier %.4f logloss %.4f' % (np.mean((pp > .5) == yte), brier_score_loss(yte, pp), log_loss(yte, pp), np.mean((pc > .5) == yte), brier_score_loss(yte, pc), log_loss(yte, pc)))
for ax, lab_ in zip(axs, ('before', 'after recalibration')): ax.plot([0, 1], [0, 1], 'g:', lw=0.8); ax.set_xlabel('predicted probability'); ax.set_ylabel('observed frequency'); ax.legend(fontsize=8, loc='upper left')
fig.tight_layout(); fs.save(fig, 'ch33_calib')

# ---- Fig 30: leakage
from sklearn.model_selection import StratifiedKFold, KFold, cross_val_score, GroupKFold
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.pipeline import make_pipeline
leak, honest = [], []
for rep in range(40):
    Xn = rng.standard_normal((60, 2000)); yn = rng.integers(0, 2, 60); cv = StratifiedKFold(5, shuffle=True, random_state=rep)
    Xs = SelectKBest(f_classif, k=20).fit_transform(Xn, yn); leak.append(cross_val_score(LogisticRegression(), Xs, yn, cv=cv).mean())
    honest.append(cross_val_score(make_pipeline(SelectKBest(f_classif, k=20), LogisticRegression()), Xn, yn, cv=cv).mean())
print('F30 selection leakage: leaky mean %.3f (min %.3f max %.3f) honest mean %.3f (min %.3f max %.3f)' % (np.mean(leak), min(leak), max(leak), np.mean(honest), min(honest), max(honest)))
# temporal leakage
N = 6000; s = np.zeros(N, int); 
for i in range(1, N): s[i] = s[i - 1] if rng.random() > 1 / 150 else 1 - s[i - 1]
z = np.cumsum(rng.standard_normal((N, 5)), axis=0) * 0.1; w = 0.5 * (2 * s - 1) + rng.standard_normal(N); Xt = np.c_[z, w]
rf = RandomForestClassifier(100, random_state=0, n_jobs=-1)
ra = cross_val_score(rf, Xt, s, cv=KFold(5, shuffle=True, random_state=0)); bl = cross_val_score(rf, Xt, s, cv=KFold(5, shuffle=False)); print('F30 random 5-fold acc', np.round(ra, 3), ra.mean().round(3), 'blocked', np.round(bl, 3), bl.mean().round(3), 'baseline majority', max(s.mean(), 1 - s.mean()).round(3), 'logistic on w only blocked', cross_val_score(LogisticRegression(), Xt[:, 5:], s, cv=KFold(5)).mean().round(3), 'mean run length', N / (np.sum(np.diff(s) != 0) + 1))
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.1)); bins = np.linspace(0.2, 1.0, 17); axs[0].hist(leak, bins, histtype='step', color='r', ls='--', label='feature selection before CV'); axs[0].hist(honest, bins, histtype='step', color='k', label='selection inside each fold')
axs[0].set_xlabel('CV accuracy on pure noise'); axs[0].set_ylabel('number of experiments'); axs[0].legend(fontsize=7, loc='upper left')
axs[1].plot(range(1, 6), ra, 'r--s', label='shuffled 5-fold'); axs[1].plot(range(1, 6), bl, 'k-o', label='blocked (contiguous) 5-fold'); axs[1].axhline(max(s.mean(), 1 - s.mean()), c='b', ls=':', label='majority-class baseline'); axs[1].set_xlabel('fold'); axs[1].set_ylabel('accuracy'); axs[1].set_ylim(0.3, 1.02); axs[1].legend(fontsize=7, loc='lower left')
fig.tight_layout(); fs.save(fig, 'ch33_leak'); print('done')
