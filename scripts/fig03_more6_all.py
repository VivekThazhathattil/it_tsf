import numpy as np, figstyle as fs, itertools
from scipy import stats, special, optimize
from scipy.spatial import cKDTree
plt = fs.plt; LS = fs.LS; rng = np.random.default_rng(21)
# ---- N1 MI estimators
def ksg(x, y, k=3):
    pts = np.c_[x, y]; N = len(x); d, _ = cKDTree(pts).query(pts, k=k+1, p=np.inf); eps = d[:, -1]
    tx = cKDTree(x[:, None]); ty = cKDTree(y[:, None])
    nx = tx.query_ball_point(x[:, None], eps-1e-12, p=np.inf, return_length=True)-1; ny = ty.query_ball_point(y[:, None], eps-1e-12, p=np.inf, return_length=True)-1
    return (special.digamma(k)+special.digamma(N)-np.mean(special.digamma(nx+1)+special.digamma(ny+1)))/np.log(2)
def binned(x, y, K):
    H, _, _ = np.histogram2d(x, y, bins=K); p = H/H.sum(); px = p.sum(1, keepdims=True); py = p.sum(0, keepdims=True); m = p > 0
    return np.sum(p[m]*np.log2(p[m]/(px@py)[m]))
def gaussI(x, y): r = np.corrcoef(x, y)[0, 1]; return -0.5*np.log2(1-r**2)
def gen(kind, N):
    if kind == 'gauss': x = rng.standard_normal(N); y = 0.8*x+0.6*rng.standard_normal(N)
    elif kind == 'quad': x = rng.uniform(-1, 1, N); y = x**2+0.1*rng.standard_normal(N)
    else: x = rng.standard_normal(N); y = rng.standard_normal(N)
    return x, y
# true MI of the quadratic dataset by quadrature
xs = np.linspace(-1, 1, 2001); ys = np.linspace(-0.5, 1.6, 4001); s = 0.1
pyx = stats.norm.pdf(ys[None, :], xs[:, None]**2, s); py = np.trapz(pyx*0.5, xs, axis=0); hy = -np.trapz(py*np.log2(py+1e-300), ys); Iq = hy-0.5*np.log2(2*np.pi*np.e*s**2)
Itrue = dict(gauss=-0.5*np.log2(1-0.64), quad=Iq, indep=0.0); print('true MI', Itrue)
R = 100
print('N=1000, %d reps: mean (std) of estimates [bit]' % R)
for kind in ['gauss', 'quad', 'indep']:
    est = {'bin10': [], 'bin30': [], 'KSG': [], 'Gauss': []}
    for _ in range(R):
        x, y = gen(kind, 1000); est['bin10'].append(binned(x, y, 10)); est['bin30'].append(binned(x, y, 30)); est['KSG'].append(ksg(x, y)); est['Gauss'].append(gaussI(x, y))
    print(kind, 'true', Itrue[kind], {k: (round(np.mean(v), 3), round(np.std(v), 3)) for k, v in est.items()})
Ns = [100, 200, 500, 1000, 2000, 4000]; fig, (a1, a2) = plt.subplots(1, 2, figsize=(9.2, 3.4))
for ax, kind in [(a1, 'quad'), (a2, 'indep')]:
    out = {k: [] for k in ['bin20', 'KSG', 'Gauss']}
    for N in Ns:
        tmp = {k: [] for k in out}
        for _ in range(30):
            x, y = gen(kind, N); tmp['bin20'].append(binned(x, y, 20)); tmp['KSG'].append(ksg(x, y)); tmp['Gauss'].append(gaussI(x, y))
        for k in out: out[k].append(np.mean(tmp[k]))
    for (k, v), c, l in zip(out.items(), 'rbc', LS[1:]): ax.semilogx(Ns, v, c, ls=l, marker='o', ms=3, label={'bin20': 'binning, $20\\times20$', 'KSG': 'KSG, $k=3$', 'Gauss': 'Gaussian formula'}[k])
    ax.axhline(Itrue[kind], color='k', label='true value'); ax.set_xlabel('number of samples $N$'); ax.set_ylabel('estimated $I(X;Y)$ (bit)')
a1.legend(fontsize=8, loc='center right'); fs.save(fig, 'ch03_more6_miest')
# ---- N2 design
s0 = 1.0
def Ilin(a, sg): return 0.5*np.log2(1+a**2*s0**2/sg**2)
print('linear probe a=1 sg=.5', Ilin(1, .5), 'a=2 sg=1.5', Ilin(2, 1.5), 'a=.5 sg=.1', Ilin(.5, .1))
th = np.linspace(-6, 6, 4001); wth = stats.norm.pdf(th)
def Isq(sg):
    yy = np.linspace(-1-8*sg, 12+8*sg, 12001); p = np.trapz(wth[:, None]*stats.norm.pdf(yy[None, :], th[:, None]**2, sg), th, axis=0); return (-np.trapz(p*np.log2(p+1e-300), yy)-0.5*np.log2(2*np.pi*np.e*sg**2))
for sg in [0.5, 1.0]: print('sigma', sg, 'linear y=theta', Ilin(1, sg), 'quadratic y=theta^2', Isq(sg))
# Lindley check
N = 200000; a, sg = 1.0, 0.5; t = rng.standard_normal(N); y = a*t+sg*rng.standard_normal(N)
v = s0**2*sg**2/(sg**2+a**2*s0**2); mu = (a*s0**2/(sg**2+a**2*s0**2))*y
KL = 0.5*(v/s0**2-1-np.log(v/s0**2)+mu**2/s0**2)/np.log(2); print('mean KL(post||prior)', KL.mean(), '+-', KL.std()/np.sqrt(N), 'MI formula', Ilin(a, sg), 'KL min/median/max', KL.min(), np.median(KL), KL.max())
sgs = np.linspace(0.2, 2.5, 25); fig, (a1, a2) = plt.subplots(1, 2, figsize=(9.2, 3.4))
a1.plot(sgs, Ilin(1, sgs), 'k', label=r'$y=\theta+n$'); a1.plot(sgs, [Isq(q) for q in sgs], 'r--', label=r'$y=\theta^2+n$'); a1.set_xlabel('noise standard deviation $\\sigma_n$'); a1.set_ylabel('information about $\\theta$ (bit)'); a1.legend()
a2.hist(KL, bins=60, color='0.75', edgecolor='k', density=True); a2.axvline(KL.mean(), color='r', ls='--', label='mean $=I(\\theta;y)=%.3f$ bit' % KL.mean()); a2.set_xlabel('$D(P_{\\theta|y}\\|P_\\theta)$ (bit)'); a2.set_ylabel('probability density'); a2.legend(); plt.tight_layout(); fs.save(fig, 'ch03_more6_design')
# ---- N3 NP enumeration
P0 = np.array([.4, .3, .2, .1]); P1 = np.array([.1, .2, .3, .4])
pts = []
for m in itertools.product([0, 1], repeat=4): m = np.array(m); pts.append((P0@m, P1@m, m))
print('deterministic tests (alpha, power):'); 
for a_, p_, m in pts: print(m, round(a_, 3), round(p_, 3))
order = np.argsort(-(P1/P0)); print('LR', P1/P0, 'order', order)
va = [0]; vp = [0]
for k in range(1, 5): idx = order[:k]; va.append(P0[idx].sum()); vp.append(P1[idx].sum())
print('NP vertices (alpha,power)', list(zip(va, vp)))
from scipy.optimize import linprog
for al in [0.2, 0.45]:
    r = linprog(-P1, A_ub=[P0], b_ub=[al], bounds=[(0, 1)]*4); print('LP alpha', al, 'max power', -r.fun, 'phi', r.x, 'NP interpolation', np.interp(al, va, vp))
rt = rng.random((20000, 4)); ra = rt@P0; rp = rt@P1; print('max over random randomised tests of power-frontier(alpha):', (rp-np.interp(ra, va, vp)).max())
fig, ax = plt.subplots(); ax.plot(va, vp, 'r--', label='Neyman--Pearson frontier'); ax.plot(ra[:1500], rp[:1500], '.', color='0.7', ms=2, label='random randomised tests'); 
ax.plot([p[0] for p in pts], [p[1] for p in pts], 'ko', label='16 deterministic tests')
for a_, p_, m in pts:
    if tuple(m) in [(0, 0, 0, 1), (0, 0, 1, 1), (0, 1, 0, 1), (1, 0, 0, 0)]: ax.annotate(''.join(map(str, m)), (a_, p_), textcoords='offset points', xytext=(4, -9), fontsize=7)
ax.set_xlabel(r'false-alarm probability $\alpha=P_0(\text{decide }H_1)$'); ax.set_ylabel(r'power $1-\beta=P_1(\text{decide }H_1)$'); ax.legend(loc='lower right', fontsize=8); fs.save(fig, 'ch03_more6_np')
# ---- N4 dependent data
n = 100; mu = 0.5; zc = stats.norm.isf(0.01)
def cov(phi, n): i = np.arange(n); return phi**np.abs(i[:, None]-i[None, :])
print('phi, n_eff, true false alarm of naive iid threshold at nominal 0.01, power sample-mean (correct thr), power GLS, D_n/n ratio')
rows = []
for phi in [0, 0.5, 0.9, 0.99]:
    S = cov(phi, n); one = np.ones(n); v_mean = one@S@one/n**2; neff = 1/(v_mean*n)*1.0; neff = 1/v_mean  # effective independent samples
    fa_naive = stats.norm.sf(zc/np.sqrt(n*v_mean))
    pw_mean = stats.norm.sf(zc*np.sqrt(v_mean)/np.sqrt(v_mean)-mu/np.sqrt(v_mean))
    q = one@np.linalg.solve(S, one); pw_gls = stats.norm.sf(zc-mu*np.sqrt(q)); Dn = 0.5*mu**2*q
    print(phi, neff, fa_naive, pw_mean, pw_gls, 'D_n nat', Dn, 'iid claim', 0.5*mu**2*n, 'ratio', Dn/(0.5*mu**2*n), 'q', q)
    rows.append((phi, neff, fa_naive, pw_mean, pw_gls, Dn))
ph = np.linspace(0, 0.995, 100); fa = []; ne = []; rat = []
for phi in ph:
    S = cov(phi, n); one = np.ones(n); vm = one@S@one/n**2; fa.append(stats.norm.sf(zc/np.sqrt(n*vm))); ne.append(1/vm); rat.append(one@np.linalg.solve(S, one)/n)
# MC check phi=.9
S = cov(0.9, n); L = np.linalg.cholesky(S); X = (L@rng.standard_normal((n, 40000))).T; thr = zc/np.sqrt(n); print('MC false alarm phi=0.9 naive', np.mean(X.mean(1) > thr))
fig, (a1, a2) = plt.subplots(1, 2, figsize=(9.2, 3.4)); a1.semilogy(ph, fa, 'k'); a1.axhline(0.01, color='r', ls='--', label='nominal $0.01$'); a1.set_xlabel(r'neighbour correlation $\phi$'); a1.set_ylabel('true false-alarm probability'); a1.legend()
a2.semilogy(ph, ne, 'k', label='effective number of independent samples'); a2.semilogy(ph, np.array(rat)*n, 'b-.', label=r'$n\times$ information ratio of the optimal test'); a2.axhline(n, color='r', ls='--', label='$n=100$ samples'); a2.set_xlabel(r'neighbour correlation $\phi$'); a2.set_ylabel('number'); a2.legend(fontsize=8, loc='lower left'); plt.tight_layout(); fs.save(fig, 'ch03_more6_dependent', params=dict(n=n))
# ---- I1 base rates
a_, pw = 0.05, 0.8; zhat = stats.norm.isf(a_/2)+stats.norm.ppf(pw)  # effect in sd units for power 0.8
mu1 = zhat; print('mu1', mu1, 'power', stats.norm.sf(stats.norm.isf(a_/2)-mu1)+stats.norm.cdf(-stats.norm.isf(a_/2)-mu1))
for pi1 in [0.5, 0.1, 0.01]:
    ppv = pi1*pw/(pi1*pw+(1-pi1)*a_); print('pi1', pi1, 'PPV', ppv, 'LR+', pw/a_)
M = 10**6; true = rng.random(M) < 0.1; z = rng.standard_normal(M)+mu1*true; p = 2*stats.norm.sf(np.abs(z)); sig = p < 0.05
print('sim: sig', sig.mean(), 'PPV', true[sig].mean(), 'false share among sig', 1-true[sig].mean(), 'power', sig[true].mean(), 'fa', sig[~true].mean())
band = (p > 0.04) & (p < 0.05); print('P(true | 0.04<p<0.05)', true[band].mean(), 'n', band.sum())
band2 = (p > 0.001) & (p < 0.005); print('P(true | 0.001<p<0.005)', true[band2].mean())
pg = np.logspace(-4, 0, 60); zz = stats.norm.isf(pg/2); LR = np.exp(mu1*zz-mu1**2/2)+np.exp(-mu1*zz-mu1**2/2); LR = LR/2*1.0  # two-sided LR at |z|: average of +-z likelihoods
pst = lambda pi1, LR: pi1*LR/(pi1*LR+1-pi1)
print('LR at p=0.05', (np.exp(mu1*1.96-mu1**2/2)+np.exp(-mu1*1.96-mu1**2/2))/2, 'bits', np.log2((np.exp(mu1*1.96-mu1**2/2)+np.exp(-mu1*1.96-mu1**2/2))/2))
pis = np.logspace(-3, np.log10(0.9), 60); fig, (a1, a2) = plt.subplots(1, 2, figsize=(9.2, 3.4))
a1.semilogx(pis, pis*pw/(pis*pw+(1-pis)*0.05), 'k', label=r'$\alpha=0.05$'); a1.semilogx(pis, pis*pw/(pis*pw+(1-pis)*0.005), 'r--', label=r'$\alpha=0.005$'); a1.set_xlabel('prior fraction of real effects $\\pi_1$'); a1.set_ylabel('real fraction among significant'); a1.legend()
for pi1, c, l in [(0.5, 'k', LS[0]), (0.1, 'r', LS[1]), (0.01, 'b', LS[2])]: a2.semilogx(pg, pst(pi1, LR), c, ls=l, label=r'$\pi_1=%.2f$' % pi1)
a2.axvline(0.05, color='0.5', ls=':'); a2.set_xlabel('observed two-sided $p$-value'); a2.set_ylabel('$P(H_1|p)$'); a2.legend(fontsize=8); plt.tight_layout(); fs.save(fig, 'ch03_more6_pvalue')
print('P(H1|p=0.05) pi=.5,.1,.01', [pst(pi1, (np.exp(mu1*1.96-mu1**2/2)+np.exp(-mu1*1.96-mu1**2/2))/2) for pi1 in [0.5, 0.1, 0.01]])
# ---- I2 AIC
Nn = 30; reps = 1500; orders = range(0, 9); sg0 = 0.5
f = lambda x: 1+x-0.5*x**2+0.8*x**3
def design(x, p): return np.vander(x, p+1, increasing=True)
gap = np.zeros(len(orders)); inll = np.zeros(len(orders)); outll = np.zeros(len(orders)); pick = np.zeros(len(orders)); pickc = np.zeros(len(orders)); pickb = np.zeros(len(orders))
xt = rng.uniform(-1, 1, 20000); yt = f(xt)+sg0*rng.standard_normal(20000)
for r_ in range(reps):
    x = rng.uniform(-1, 1, Nn); y = f(x)+sg0*rng.standard_normal(Nn); aic = []; aicc = []; bic = []
    for i, p in enumerate(orders):
        A = design(x, p); b = np.linalg.lstsq(A, y, rcond=None)[0]; rss = np.sum((y-A@b)**2); s2 = rss/Nn; ll = -0.5*Nn*(np.log(2*np.pi*s2)+1)
        llt = np.sum(-0.5*np.log(2*np.pi*s2)-(yt[:3000]-design(xt[:3000], p)@b)**2/(2*s2))*Nn/3000
        inll[i] += ll; outll[i] += llt; k = p+2; aic.append(-2*ll+2*k); aicc.append(-2*ll+2*k*Nn/(Nn-k-1)); bic.append(-2*ll+k*np.log(Nn))
    pick[np.argmin(aic)] += 1; pickc[np.argmin(aicc)] += 1; pickb[np.argmin(bic)] += 1
inll /= reps; outll /= reps; gp = inll-outll; ks = np.array(list(orders))+2
print('order, k, mean in-sample loglik, mean out-of-sample loglik (N-sample total), gap, k*N/(N-k-1)')
for i, p in enumerate(orders): print(p, ks[i], round(inll[i], 2), round(outll[i], 2), round(gp[i], 2), round(ks[i]*Nn/(Nn-ks[i]-1), 2))
print('picked order AIC', pick/reps, 'AICc', pickc/reps, 'BIC', pickb/reps)
fig, (a1, a2) = plt.subplots(1, 2, figsize=(9.2, 3.4)); a1.plot(list(orders)[:6], inll[:6], 'k', marker='o', ms=3, label='in-sample'); a1.plot(list(orders)[:6], outll[:6], 'r--', marker='s', ms=3, label='fresh data'); a1.set_xlabel('polynomial order'); a1.set_ylabel('log-likelihood (nat)'); a1.legend(loc='lower right')
a2.plot(ks[:6], gp[:6], 'k', marker='o', ms=3, label='measured gap'); a2.plot(ks[:6], ks[:6], 'r--', label='AIC: $k$'); a2.plot(ks[:6], (ks*Nn/(Nn-ks-1))[:6], 'b-.', label='small-sample: $kN/(N-k-1)$'); a2.set_xlabel('parameters $k$'); a2.set_ylabel('in-sample minus fresh (nat)'); a2.legend(fontsize=8); plt.tight_layout(); fs.save(fig, 'ch03_more6_aic', params=dict(N=Nn, reps=reps))
