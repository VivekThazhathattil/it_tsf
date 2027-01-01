"""Extra numbers for ml3: Frisch-Waugh, split conformal, XGB-style leaf weight, AdaBoost round, OLS-vs-Bayes."""
import numpy as np
from sklearn.ensemble import RandomForestRegressor as RF
rng = np.random.default_rng(1)
n = 200; z = rng.normal(size=n); x = 0.8*z+0.6*rng.normal(size=n); y = 2*x-3*z+0.5*rng.normal(size=n)
b_simple = np.polyfit(x, y, 1)[0]; X = np.c_[np.ones(n), x, z]; b = np.linalg.lstsq(X, y, rcond=None)[0]
Z = np.c_[np.ones(n), z]; rx = x-Z@np.linalg.lstsq(Z, x, rcond=None)[0]; ry = y-Z@np.linalg.lstsq(Z, y, rcond=None)[0]
print('simple slope', b_simple, 'multiple', b, 'FWL', (rx@ry)/(rx@rx))
# split conformal, heteroscedastic
def gen(m): x = rng.uniform(0, 1, m); return x[:, None], np.sin(4*x)+(0.05+0.4*x)*rng.normal(size=m)
Xtr, ytr = gen(500); Xc, yc = gen(500); Xt, yt = gen(20000)
m = RF(200, min_samples_leaf=5, random_state=0).fit(Xtr, ytr); s = np.abs(yc-m.predict(Xc)); q = np.quantile(s, np.ceil((len(s)+1)*0.9)/len(s))
cov = np.abs(yt-m.predict(Xt)) <= q; print('conformal q', q, 'coverage', cov.mean(), 'coverage x<0.2', cov[Xt[:, 0] < 0.2].mean(), 'x>0.8', cov[Xt[:, 0] > 0.8].mean())
# bootstrap CI for slope
n = 40; x = rng.uniform(0, 1, n); y = 1+2*x+0.5*rng.normal(size=n); bs = []
for _ in range(2000):
    i = rng.integers(0, n, n); bs.append(np.polyfit(x[i], y[i], 1)[0])
X = np.c_[np.ones(n), x]; XtXi = np.linalg.inv(X.T@X); b = XtXi@X.T@y; r = y-X@b; se = np.sqrt(r@r/(n-2)*XtXi[1, 1]); print('slope', b[1], 'classical se', se, 'bootstrap sd', np.std(bs), 'boot 95%', np.percentile(bs, [2.5, 97.5]))
# xgboost-style leaf: logistic, one leaf with 4 samples labels 1,1,0,0, F=0
p = np.full(4, .5); yv = np.array([1, 1, 0, 0.]); g = p-yv; h = p*(1-p); print('G', g.sum(), 'H', h.sum())
yv = np.array([1, 1, 1, 0.]); p = np.full(4, 0.5); G = (p-yv).sum(); H = (p*(1-p)).sum(); print('leaf w lam=0', -G/H, 'lam=1', -G/(H+1), 'gain-term G^2/(H+lam)', G**2/(H+1))
# split gain example: left G=-2,H=0.5 ; right G=1.0 H=0.5? compute with data above: left rows (1,1) right rows (1,0)
GL = -1.0; HL = 0.5; GR = -0.0; HR = 0.5; lam = 1; gam = 0.5
print('gain', 0.5*(GL**2/(HL+lam)+GR**2/(HR+lam)-(GL+GR)**2/(HL+HR+lam))-gam)
# AdaBoost round: 10 pts, 3 misclassified w=0.1 -> eps .3
print('eps=0.3: alpha', 0.5*np.log(0.7/0.3), 'new weights wrong', 0.1*np.exp(0.5*np.log(0.7/0.3))/ (2*np.sqrt(0.3*0.7)), 'right', 0.1*np.exp(-0.5*np.log(0.7/0.3))/(2*np.sqrt(0.3*0.7)), 'Z', 2*np.sqrt(0.21))
# LDA direction 2 gaussians
mu0 = np.array([0, 0]); mu1 = np.array([2, 1]); S = np.array([[1, .5], [.5, 1]]); w = np.linalg.solve(S, mu1-mu0); print('LDA w', w, 'b', -0.5*(mu1+mu0)@w, 'Mahalanobis^2', (mu1-mu0)@w, 'Bayes err', __import__('scipy.stats').stats.norm.cdf(-np.sqrt((mu1-mu0)@w)/2))
# XOR gain
H = lambda p: 0 if p in (0, 1) else -p*np.log2(p)-(1-p)*np.log2(1-p); print('XOR parent H', H(.5), 'after split on x1', 0.5*H(.5)+0.5*H(.5))
