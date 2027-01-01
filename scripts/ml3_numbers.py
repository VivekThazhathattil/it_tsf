"""Numbers for batch ml3 (S7 regression, S8 classification). Prints all quoted values."""
import numpy as np, warnings; warnings.filterwarnings('ignore')
from sklearn import datasets, metrics
from sklearn.linear_model import LinearRegression, Ridge, Lasso, ElasticNet, LogisticRegression
from sklearn.tree import DecisionTreeRegressor, DecisionTreeClassifier
from sklearn.ensemble import RandomForestRegressor, RandomForestClassifier, GradientBoostingRegressor, AdaBoostClassifier, GradientBoostingClassifier, BaggingClassifier, StackingClassifier, VotingClassifier
from sklearn.svm import SVR, SVC
from sklearn.neighbors import KNeighborsRegressor, KNeighborsClassifier
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import RBF, WhiteKernel
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis as LDA, QuadraticDiscriminantAnalysis as QDA
from sklearn.naive_bayes import GaussianNB, MultinomialNB, BernoulliNB
from sklearn.model_selection import train_test_split
from sklearn.inspection import permutation_importance
rng = np.random.default_rng(0)
P = lambda *a: print(*a)
def sec(s): print('\n=====', s)
sec('7.3 QR vs normal eq conditioning')
x = np.linspace(0, 1, 30); V = np.vander(x, 12, increasing=True); w = np.ones(12); y = V@w
print('cond V', np.linalg.cond(V), 'cond V^TV', np.linalg.cond(V.T@V))
bn = np.linalg.solve(V.T@V, V.T@y); bq = np.linalg.lstsq(V, y, rcond=None)[0]
print('err NE', np.linalg.norm(bn-w), 'err lstsq', np.linalg.norm(bq-w))
X = rng.normal(size=(50, 3)); H = X@np.linalg.solve(X.T@X, X.T); print('trace H', np.trace(H), 'H^2=H', np.allclose(H@H, H), 'max lev', H.diagonal().max())
sec('7.4 assumptions: heteroscedastic SE coverage, VIF')
nrep, n = 4000, 50; cov_c = cov_r = 0
for _ in range(nrep):
    x = rng.uniform(0, 1, n); e = rng.normal(size=n)*(0.1+2*x**2); y = 1+2*x+e
    X = np.c_[np.ones(n), x]; XtXi = np.linalg.inv(X.T@X); b = XtXi@X.T@y; r = y-X@b
    se_c = np.sqrt(r@r/(n-2)*XtXi[1,1]); h = (X@XtXi*X).sum(1)
    S = XtXi@(X.T*(r**2/(1-h)**2))@X@XtXi; se_r = np.sqrt(S[1,1])
    cov_c += abs(b[1]-2) < 1.96*se_c; cov_r += abs(b[1]-2) < 1.96*se_r
print('coverage classical', cov_c/nrep, 'HC3', cov_r/nrep)
n = 100; z = rng.normal(size=n); x1 = z+0.05*rng.normal(size=n); x2 = z+0.05*rng.normal(size=n)
r2 = np.corrcoef(x1, x2)[0,1]**2; print('corr', np.sqrt(r2), 'VIF', 1/(1-r2))
bs = []
for _ in range(2000):
    z = rng.normal(size=n); x1 = z+0.05*rng.normal(size=n); x2 = z+0.05*rng.normal(size=n); y = x1+x2+rng.normal(size=n)
    bs.append(np.linalg.lstsq(np.c_[x1, x2], y, rcond=None)[0])
bs = np.array(bs); print('beta mean', bs.mean(0), 'sd', bs.std(0), 'sd of sum', (bs.sum(1)).std())
sec('7.5 polynomial: Runge, degree sweep')
f = lambda x: 1/(1+25*x**2)
for deg in [4, 8, 12, 16]:
    xe = np.linspace(-1, 1, deg+1); c = np.polyfit(xe, f(xe), deg); xt = np.linspace(-1, 1, 2001)
    xc = np.cos(np.pi*(np.arange(deg+1)+.5)/(deg+1)); cc = np.polynomial.chebyshev.chebfit(xc, f(xc), deg)
    print(deg, 'equi max err', np.abs(np.polyval(c, xt)-f(xt)).max(), 'cheb', np.abs(np.polynomial.chebyshev.chebval(xt, cc)-f(xt)).max())
xtr = rng.uniform(-1, 1, 30); ytr = np.sin(3*xtr)+0.2*rng.normal(size=30); xte = rng.uniform(-1, 1, 2000); yte = np.sin(3*xte)+0.2*rng.normal(size=2000)
for d in [1, 3, 5, 9, 15, 20]:
    c = np.polyfit(xtr, ytr, d); print('deg', d, 'train', np.mean((np.polyval(c, xtr)-ytr)**2), 'test', np.mean((np.polyval(c, xte)-yte)**2))
sec('7.5 nonlinear LS Gauss-Newton')
from scipy.optimize import curve_fit
t = np.linspace(0, 5, 20); yy = 2*np.exp(-0.8*t)+0.02*rng.normal(size=20)
p, cv = curve_fit(lambda t, a, k: a*np.exp(-k*t), t, yy, p0=[1, 1]); print('fit', p, np.sqrt(np.diag(cv)))
a, k = 1., 1.
for it in range(8):
    r = yy-a*np.exp(-k*t); J = np.c_[np.exp(-k*t), -a*t*np.exp(-k*t)]; d = np.linalg.lstsq(J, r, rcond=None)[0]; a, k = a+d[0], k+d[1]; print(it, a, k, (r@r))
sec('7.6 ridge SVD dof, lasso soft threshold')
X = rng.normal(size=(100, 5))*np.array([3, 2, 1, .5, .2]); s = np.linalg.svd(X, compute_uv=False)
for lam in [0, 1, 10, 100]: print(lam, 'dof', np.sum(s**2/(s**2+lam)))
print('s', s)
sec('7.6/7.7 lasso vs elastic net on correlated predictors')
n = 100; z = rng.normal(size=n)
Xc = np.c_[[z+0.1*rng.normal(size=n) for _ in range(4)]].T; yc = Xc.sum(1)+0.5*rng.normal(size=n)
print('lasso', Lasso(0.3).fit(Xc, yc).coef_); print('enet', ElasticNet(0.3, l1_ratio=0.3).fit(Xc, yc).coef_); print('ridge', Ridge(10).fit(Xc, yc).coef_)
# sparse recovery p>n
n, p = 40, 100; Xs = rng.normal(size=(n, p)); bt = np.zeros(p); bt[:5] = [3, -2, 1.5, 2, -1]; ys = Xs@bt+0.1*rng.normal(size=n)
l = Lasso(0.1).fit(Xs, ys); print('lasso nnz', (l.coef_ != 0).sum(), 'support true found', (l.coef_[:5] != 0).sum())
sec('7.8 Bayesian linear regression')
xs = np.array([-1, -.5, 0, .5, 1.]); ys_ = 0.5+1.2*xs+0.2*rng.normal(size=5); Phi = np.c_[np.ones(5), xs]; al, sg = 1.0, 0.2
SN = np.linalg.inv(al*np.eye(2)+Phi.T@Phi/sg**2); mN = SN@Phi.T@ys_/sg**2
print('mN', mN, 'SN diag', np.diag(SN), 'OLS', np.linalg.lstsq(Phi, ys_, rcond=None)[0])
for x0 in [0, 1, 3]: ph = np.array([1, x0]); print('x0', x0, 'pred sd', np.sqrt(sg**2+ph@SN@ph), 'epistemic', np.sqrt(ph@SN@ph))
sec('7.9-7.13 extrapolation and tree/forest/gbm/knn')
xtr = np.sort(rng.uniform(0, 1, 100)); ytr = 2*xtr+0.1*rng.normal(size=100); xte = np.array([[1.5], [2.0]])
for name, m in [('tree', DecisionTreeRegressor(min_samples_leaf=5)), ('rf', RandomForestRegressor(200, random_state=0)), ('gbm', GradientBoostingRegressor(random_state=0)), ('knn', KNeighborsRegressor(5)), ('lin', LinearRegression()), ('svr-rbf', SVR(C=10))]:
    m.fit(xtr[:, None], ytr); print(name, m.predict(xte), 'truth', 2*xte.ravel())
# tree stump numbers
xx = np.array([1, 2, 3, 4, 5, 6.]); yy = np.array([1.1, 0.9, 1.0, 3.1, 2.9, 3.0])
best = min(((np.sum((yy[xx <= t]-yy[xx <= t].mean())**2)+np.sum((yy[xx > t]-yy[xx > t].mean())**2), t) for t in [1.5, 2.5, 3.5, 4.5, 5.5])); print('best split', best, 'SST', np.sum((yy-yy.mean())**2))
# gbm by hand with shrinkage on this data
F = np.full(6, yy.mean()); 
for m in range(3):
    r = yy-F; t = 3.5; pred = np.where(xx <= t, r[xx <= t].mean(), r[xx > t].mean()); F = F+0.5*pred; print('round', m, F.round(3), 'mse', np.mean((yy-F)**2))
# RF OOB
Xr = rng.normal(size=(500, 5)); yr = Xr[:, 0]**2+Xr[:, 1]+0.3*rng.normal(size=500)
rf = RandomForestRegressor(300, oob_score=True, random_state=0).fit(Xr, yr); Xt = rng.normal(size=(5000, 5)); yt = Xt[:, 0]**2+Xt[:, 1]+0.3*rng.normal(size=5000)
print('rf oob R2', rf.oob_score_, 'test R2', rf.score(Xt, yt), 'train R2', rf.score(Xr, yr))
sec('7.12 SVR')
xs = np.sort(rng.uniform(-3, 3, 60)); ys = np.sinc(xs)+0.05*rng.normal(size=60); ys[5] += 3
for eps in [0.01, 0.1, 0.5]:
    m = SVR(C=10, epsilon=eps, gamma=1).fit(xs[:, None], ys); print('eps', eps, 'n SV', len(m.support_), 'of 60')
sec('7.13 kNN regression')
xtr = np.sort(rng.uniform(0, 1, 200)); ytr = np.sin(2*np.pi*xtr)+0.3*rng.normal(size=200); xt = np.linspace(0, 1, 500); yt = np.sin(2*np.pi*xt)
for k in [1, 5, 20, 80]:
    m = KNeighborsRegressor(k).fit(xtr[:, None], ytr); print('k', k, 'mse vs truth', np.mean((m.predict(xt[:, None])-yt)**2), 'at boundary x=0', m.predict([[0.0]]), 'truth 0')
sec('7.14 GP')
xs = np.array([-4, -3, -1, 0, 2.]); ys = np.sin(xs); k = lambda a, b, l=1.: np.exp(-0.5*(a[:, None]-b[None])**2/l**2)
sn = 0.1; K = k(xs, xs)+sn**2*np.eye(5); xq = np.array([1., 5.]); ks = k(xq, xs); mu = ks@np.linalg.solve(K, ys); var = 1-np.einsum('ij,ji->i', ks, np.linalg.solve(K, ks.T))
print('mu', mu, 'truth', np.sin(xq), 'sd', np.sqrt(var))
for n in [1000, 2000, 4000]:
    import time; A = rng.normal(size=(n, n)); A = A@A.T+n*np.eye(n); t0 = time.time(); np.linalg.cholesky(A); print(n, 'chol time', time.time()-t0)
xs = np.sort(rng.uniform(0, 10, 30)); ys = np.sin(xs)+0.2*rng.normal(size=30)
for l0 in [0.1, 1.0, 10.]:
    g = GaussianProcessRegressor(RBF(l0)+WhiteKernel(0.04), optimizer=None).fit(xs[:, None], ys); print('l', l0, 'LML', g.log_marginal_likelihood_value_)
g = GaussianProcessRegressor(RBF(1.0)+WhiteKernel(0.1)).fit(xs[:, None], ys); print('opt kernel', g.kernel_, 'LML', g.log_marginal_likelihood_value_)
sec('7.15 metrics')
yt = np.array([3., -0.5, 2, 7, 4.2]); yp = np.array([2.5, 0.0, 2, 8, 4.0]); print('mse', metrics.mean_squared_error(yt, yp), 'rmse', metrics.mean_squared_error(yt, yp)**.5, 'mae', metrics.mean_absolute_error(yt, yp), 'medae', metrics.median_absolute_error(yt, yp), 'r2', metrics.r2_score(yt, yp))
yp2 = yp.copy(); yp2[3] = 17; print('outlier: mse', metrics.mean_squared_error(yt, yp2), 'rmse', metrics.mean_squared_error(yt, yp2)**.5, 'mae', metrics.mean_absolute_error(yt, yp2), 'medae', metrics.median_absolute_error(yt, yp2))
n = 30; x = rng.normal(size=(n, 1)); y = x[:, 0]+rng.normal(size=n); xj = np.c_[x, rng.normal(size=(n, 10))]
for cols in [1, 4, 11]:
    m = LinearRegression().fit(xj[:, :cols], y); r2 = m.score(xj[:, :cols], y); print('p', cols, 'R2', r2, 'adj', 1-(1-r2)*(n-1)/(n-cols-1))
print('R2 negative: test-set R2 of constant train mean', metrics.r2_score([1., 2, 3], [5, 5, 5]))
sec('7.16 CI vs PI, bootstrap, conformal')
n = 25; reps = 20000; c_ci = c_pi = 0
from scipy import stats
for _ in range(reps):
    x = rng.uniform(0, 1, n); y = 1+2*x+0.5*rng.normal(size=n); X = np.c_[np.ones(n), x]; XtXi = np.linalg.inv(X.T@X); b = XtXi@X.T@y; r = y-X@b; s = np.sqrt(r@r/(n-2)); x0 = np.array([1, 0.5]); h = x0@XtXi@x0
    t = stats.t.ppf(.975, n-2); m0 = x0@b; ynew = 2+0.5*rng.normal()
    c_ci += abs(m0-2) < t*s*np.sqrt(h); c_pi += abs(ynew-m0) < t*s*np.sqrt(1+h)
print('cov CI (of mean)', c_ci/reps, 'PI (of new y)', c_pi/reps, 'width ratio sqrt((1+h)/h) at x0=0.5, n=25 approx')
print('h typical', h)
sec('8.1 multiclass')
Xi, yi = datasets.load_iris(return_X_y=True); Xtr, Xte, ytr, yte = train_test_split(Xi, yi, random_state=0, stratify=yi)
from sklearn.multiclass import OneVsRestClassifier, OneVsOneClassifier
print('OvR #clf', 3, 'OvO #clf', 3, 'K=10: OvR 10 OvO 45')
print('multinomial', LogisticRegression(max_iter=1000).fit(Xtr, ytr).score(Xte, yte), 'OvR', OneVsRestClassifier(LogisticRegression(max_iter=1000)).fit(Xtr, ytr).score(Xte, yte))
cm = np.array([[50, 0, 0], [5, 40, 5], [0, 2, 48]]) # hypothetical
yt_ = np.repeat([0, 1, 2], cm.sum(1)); yp_ = np.concatenate([np.repeat([0, 1, 2], row) for row in cm])
for av in ['micro', 'macro', 'weighted']: print(av, metrics.f1_score(yt_, yp_, average=av))
sec('8.2 separable logistic divergence')
Xsep = np.array([[-2.], [-1], [1], [2]]); ysep = np.array([0, 0, 1, 1])
for C in [1, 100, 1e4, 1e6]: print('C', C, LogisticRegression(C=C, max_iter=10000).fit(Xsep, ysep).coef_)
# softmax gradient check
z = np.array([2., 1, 0.1]); p = np.exp(z)/np.exp(z).sum(); yv = np.array([1, 0, 0.]); g = p-yv
num = np.array([(-np.log(np.exp(z+e)[0]/np.exp(z+e).sum()) + np.log(np.exp(z-e)[0]/np.exp(z-e).sum()))/2e-6 for e in 1e-6*np.eye(3)]); print('p', p, 'grad', g, 'num', num)
sec('8.4 kNN scaling and dimension')
X, y = datasets.load_wine(return_X_y=True); Xtr, Xte, ytr, yte = train_test_split(X, y, random_state=1, stratify=y)
from sklearn.preprocessing import StandardScaler
print('wine kNN raw', KNeighborsClassifier(5).fit(Xtr, ytr).score(Xte, yte), 'scaled', KNeighborsClassifier(5).fit(StandardScaler().fit(Xtr).transform(Xtr), ytr).score(StandardScaler().fit(Xtr).transform(Xte), yte))
for d in [2, 10, 100, 1000]:
    Z = rng.uniform(size=(500, d)); q = rng.uniform(size=d); dd = np.linalg.norm(Z-q, axis=1); print('d', d, 'max/min dist', dd.max()/dd.min(), 'rel contrast (max-min)/min', (dd.max()-dd.min())/dd.min())
sec('8.5 NB')
# spam toy with Laplace
docs = {'spam': ['buy', 'buy', 'cheap', 'now'], 'ham': ['meeting', 'now', 'report', 'now']}
print('spam: buy2 cheap1 now1 (4 tokens); ham: meeting1 now2 report1 (4); V = {buy,cheap,now,meeting,report}=5')
V = 5; ps = lambda c, w: (c+1)/(4+V)
sp = 0.5*ps(2, 'buy')*ps(0, 'meeting')*ps(1, 'now'); hm = 0.5*ps(0, 'buy')*ps(1, 'meeting')*ps(2, 'now'); print('doc buy meeting now: spam', sp, 'ham', hm, 'P spam', sp/(sp+hm))
print('no smoothing doc "buy report": spam', 0.5*(2/4)*(0/4), ' ham', 0.5*0*(1/4))
Xb = (np.random.default_rng(1).uniform(size=(2000, 20)) < 0.5).astype(int); 
sec('8.6 tree pruning')
Xb, yb = datasets.load_breast_cancer(return_X_y=True); Xtr, Xte, ytr, yte = train_test_split(Xb, yb, random_state=0, stratify=yb)
t = DecisionTreeClassifier(random_state=0).fit(Xtr, ytr); path = t.cost_complexity_pruning_path(Xtr, ytr); print('full tree leaves', t.get_n_leaves(), 'train', t.score(Xtr, ytr), 'test', t.score(Xte, yte), 'n alphas', len(path.ccp_alphas))
for a in [0, 0.002, 0.01, 0.02, 0.05]:
    tt = DecisionTreeClassifier(random_state=0, ccp_alpha=a).fit(Xtr, ytr); print('alpha', a, 'leaves', tt.get_n_leaves(), 'test', tt.score(Xte, yte))
# info gain example 
H = lambda p: -sum(q*np.log2(q) for q in p if q > 0); print('H(9/14)', H([9/14, 5/14]), 'split gain example', H([.5, .5])-(0.5*H([1, 0])+0.5*H([.5,.5]))) 
print('gini vs entropy p=0.3', 2*.3*.7, H([.3, .7]))
sec('8.7 MDI vs permutation importance')
n = 1000; Xn = np.c_[rng.normal(size=n), rng.integers(0, 2, size=n), rng.integers(0, 1000, size=n)]; yn = (Xn[:, 1]*1.0+0.5*rng.normal(size=n) > 0.5).astype(int)
Xn2 = np.c_[Xn, Xn[:, 1]+0.05*rng.normal(size=n)]
rf = RandomForestClassifier(300, random_state=0).fit(Xn[:700], yn[:700]); print('MDI [noise cont, true binary, noise ID-like]', rf.feature_importances_.round(3), 'test acc', rf.score(Xn[700:], yn[700:]))
pi = permutation_importance(rf, Xn[700:], yn[700:], n_repeats=20, random_state=0); print('perm', pi.importances_mean.round(3))
rf2 = RandomForestClassifier(300, random_state=0).fit(Xn2[:700], yn[:700]); pi2 = permutation_importance(rf2, Xn2[700:], yn[700:], n_repeats=20, random_state=0); print('corr dup: MDI', rf2.feature_importances_.round(3), 'perm', pi2.importances_mean.round(3))
sec('8.8 SVM C, gamma')
Xm, ym = datasets.make_moons(300, noise=0.3, random_state=0); Xtr, Xte, ytr, yte = train_test_split(Xm, ym, random_state=0)
for C in [0.01, 1, 100]:
    s = SVC(kernel='linear', C=C).fit(Xtr, ytr); print('linear C', C, 'nSV', s.n_support_.sum(), 'test', s.score(Xte, yte))
for g in [0.1, 1, 10, 100]:
    s = SVC(gamma=g, C=1).fit(Xtr, ytr); print('rbf gamma', g, 'nSV', s.n_support_.sum(), 'train', s.score(Xtr, ytr), 'test', s.score(Xte, yte))
lr = LogisticRegression().fit(Xtr, ytr); print('logreg test', lr.score(Xte, yte))
sec('8.9-8.11 ensembles')
Xm, ym = datasets.make_classification(2000, 20, n_informative=5, random_state=0, flip_y=0.05); Xtr, Xte, ytr, yte = train_test_split(Xm, ym, random_state=0)
base = DecisionTreeClassifier(max_depth=None, random_state=0).fit(Xtr, ytr); print('tree', base.score(Xte, yte))
print('bagging', BaggingClassifier(DecisionTreeClassifier(), 100, random_state=0).fit(Xtr, ytr).score(Xte, yte))
print('RF', RandomForestClassifier(200, random_state=0).fit(Xtr, ytr).score(Xte, yte))
print('stump', DecisionTreeClassifier(max_depth=1).fit(Xtr, ytr).score(Xte, yte), 'adaboost stumps', AdaBoostClassifier(DecisionTreeClassifier(max_depth=1), n_estimators=200, algorithm='SAMME', random_state=0).fit(Xtr, ytr).score(Xte, yte))
print('GB', GradientBoostingClassifier(random_state=0).fit(Xtr, ytr).score(Xte, yte))
st = StackingClassifier([('rf', RandomForestClassifier(100, random_state=0)), ('lr', LogisticRegression(max_iter=1000)), ('knn', KNeighborsClassifier())], LogisticRegression()).fit(Xtr, ytr); print('stack', st.score(Xte, yte), 'lr', LogisticRegression(max_iter=1000).fit(Xtr, ytr).score(Xte, yte))
# ensemble variance rho
for rho in [0, 0.3, 0.8]: print('rho', rho, 'var B=100 / sigma2', rho+(1-rho)/100)
# Adaboost by hand
w = np.ones(10)/10; eps = 0.3; alpha = 0.5*np.log((1-eps)/eps); print('alpha for eps .3', alpha, 'weights factor wrong', np.exp(alpha), 'right', np.exp(-alpha), 'sum new wrong', 0.3*np.exp(alpha), 'right', 0.7*np.exp(-alpha))
sec('8.12 LDA/QDA')
rs = np.random.default_rng(3); 
for name, S1, S2 in [('equal cov', np.eye(2), np.eye(2)), ('unequal cov', np.eye(2), np.diag([4., 0.25]))]:
    Xa = np.r_[rs.multivariate_normal([0, 0], S1, 500), rs.multivariate_normal([1.5, 1.5], S2, 500)]; ya = np.r_[np.zeros(500), np.ones(500)]
    Xb_ = np.r_[rs.multivariate_normal([0, 0], S1, 5000), rs.multivariate_normal([1.5, 1.5], S2, 5000)]; yb_ = np.r_[np.zeros(5000), np.ones(5000)]
    print(name, 'LDA', LDA().fit(Xa, ya).score(Xb_, yb_), 'QDA', QDA().fit(Xa, ya).score(Xb_, yb_), 'LR', LogisticRegression().fit(Xa, ya).score(Xb_, yb_))
# params count
d = 20; K = 3; print('params LDA', K*d+d*(d+1)//2, 'QDA', K*d+K*d*(d+1)//2)
# Fisher: n small QDA fails
Xa = rs.normal(size=(30, 25)); ya = np.r_[np.zeros(15), np.ones(15)]; Xa[ya == 1] += 0.5
try: print('QDA n=30 d=25 train acc', QDA().fit(Xa, ya).score(Xa, ya))
except Exception as e: print(e)
sec('8.13 NN classification (numpy MLP, XOR/moons)')
def mlp(X, y, h=16, lr=0.5, ep=3000, seed=0):
    r = np.random.default_rng(seed); W1 = r.normal(size=(2, h))*0.7; b1 = np.zeros(h); W2 = r.normal(size=(h, 1))*0.7; b2 = 0.; n = len(y)
    for _ in range(ep):
        H = np.tanh(X@W1+b1); p = 1/(1+np.exp(-(H@W2+b2))); d = (p-y[:, None])/n
        gW2 = H.T@d; gb2 = d.sum(); dH = d@W2.T*(1-H**2); gW1 = X.T@dH; gb1 = dH.sum(0); W1 -= lr*gW1; b1 -= lr*gb1; W2 -= lr*gW2; b2 -= lr*gb2
    return lambda Z: (1/(1+np.exp(-(np.tanh(Z@W1+b1)@W2+b2))))[:, 0]
Xm, ym = datasets.make_moons(400, noise=0.2, random_state=0); Xtr, Xte, ytr, yte = train_test_split(Xm, ym, random_state=0)
f = mlp(Xtr, ytr.astype(float)); print('MLP moons train', np.mean((f(Xtr) > .5) == ytr), 'test', np.mean((f(Xte) > .5) == yte), 'logreg test', LogisticRegression().fit(Xtr, ytr).score(Xte, yte))
Xx = np.array([[0, 0], [0, 1], [1, 0], [1, 1.]]); yx = np.array([0, 1, 1, 0.]); fx = mlp(Xx, yx, h=4, ep=5000); print('XOR', fx(Xx).round(3))
sec('8.14-8.17 metrics')
tp, fn, fp, tn = 40, 10, 30, 920; N = tp+fn+fp+tn
prec = tp/(tp+fp); rec = tp/(tp+fn); spec = tn/(tn+fp); f1 = 2*prec*rec/(prec+rec); acc = (tp+tn)/N; bal = (rec+spec)/2; mcc = (tp*tn-fp*fn)/np.sqrt((tp+fp)*(tp+fn)*(tn+fp)*(tn+fn))
print('acc', acc, 'prec', prec, 'rec', rec, 'spec', spec, 'f1', f1, 'bal', bal, 'mcc', mcc, 'kappa-ish; trivial acc', (tn+fp)/N)
# trivial classifier mcc
print('always-positive: f1', 2*(50/1000)/(1+50/1000)*1/1, )
# AUC = Mann-Whitney
sp = rng.normal(1, 1, 200); sn = rng.normal(0, 1, 800); s = np.r_[sp, sn]; yy = np.r_[np.ones(200), np.zeros(800)]
mw = np.mean(sp[:, None] > sn[None, :])+0.5*np.mean(sp[:, None] == sn[None, :]); print('AUC sklearn', metrics.roc_auc_score(yy, s), 'MW', mw, 'AP', metrics.average_precision_score(yy, s), 'prevalence', 0.2)
sp = rng.normal(1, 1, 20); sn = rng.normal(0, 1, 9980); yy = np.r_[np.ones(20), np.zeros(9980)]; s = np.r_[sp, sn]; print('rare 0.2%: AUC', metrics.roc_auc_score(yy, s), 'AP', metrics.average_precision_score(yy, s), 'baseline', 0.002)
# AUC invariance to monotone, calibration, interp pitfalls
print('AUC under exp transform', metrics.roc_auc_score(yy, np.exp(3*s)))
# AP vs trapezoid
print('PR trapezoid', metrics.auc(*metrics.precision_recall_curve(yy, s)[1::-1]))
sec('8.18 Brier decomposition, overconfidence')
n = 20000; pt = rng.uniform(0.05, 0.95, n); yb = (rng.uniform(size=n) < pt).astype(float)
for name, ph in [('true', pt), ('overconf', 1/(1+np.exp(-3*np.log(pt/(1-pt))))), ('constant base rate', np.full(n, yb.mean()))]:
    ph = np.clip(ph, 1e-12, 1-1e-12); print(name, 'Brier', np.mean((ph-yb)**2), 'logloss', metrics.log_loss(yb, ph), 'AUC', metrics.roc_auc_score(yb, ph))
sec('8.19 cost sensitive')
c_fn, c_fp = 10, 1; print('threshold p* = c_fp/(c_fp+c_fn) =', c_fp/(c_fp+c_fn))
sp = rng.normal(1.5, 1, 5000); sn = rng.normal(0, 1, 95000)
sc = np.r_[sp, sn]; yy = np.r_[np.ones(5000), np.zeros(95000)]; ths = np.linspace(-3, 5, 801)
cost = [c_fn*np.sum((sc <= t) & (yy == 1))+c_fp*np.sum((sc > t) & (yy == 0)) for t in ths]; acc_ = [np.mean((sc > t) == yy) for t in ths]
print('min cost thr', ths[np.argmin(cost)], 'cost', min(cost), 'acc-opt thr', ths[np.argmax(acc_)], 'cost at acc-opt', cost[np.argmax(acc_)], 'cost at 0.75 (default 0.5 on balanced)', cost[np.argmin(abs(ths-0.75))])
# Bayes: posterior-odds threshold for Gaussian equal var: t = 0.75 + ln(odds)/1.5
pi = 0.05; tstar = 0.75+np.log((1-pi)/pi*c_fp/c_fn)/1.5; print('analytic thr', tstar)
sec('8.3 decision boundary of logistic')
print('boundary w.x+b=logit(tau); tau=0.9 -> logit', np.log(.9/.1), 'tau=0.1', np.log(.1/.9))
