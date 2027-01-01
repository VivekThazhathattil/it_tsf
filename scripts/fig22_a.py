"""Figures for chapter 22 (part a): detection, estimation, projections."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
from figstyle import plt, LS
from scipy import stats, optimize
rng = np.random.default_rng(22)

# ROC
fig, ax = plt.subplots(figsize=(4.2, 3.6))
pf = np.linspace(1e-6, 1 - 1e-6, 800)
for d, c in zip([0.5, 1, 2, 3], 'kbrg'):
    ax.plot(pf, stats.norm.sf(stats.norm.isf(pf) - d), c, ls=LS[['k', 'b', 'r', 'g'].index(c)], label=f"$d'={d}$")
ax.plot([0, 1], [0, 1], color='0.5', lw=0.8)
ax.set_xlabel('false-alarm probability $P_{FA}$'); ax.set_ylabel('detection probability $P_D$'); ax.legend(loc='lower right')
fs.save(fig, 'ch22_roc', params=dict(d=[0.5, 1, 2, 3]))
print('ROC d=2 at PFA=0.01: PD=', stats.norm.sf(stats.norm.isf(0.01) - 2))

# Bayes threshold
d = 3.0; x = np.linspace(-4, 7.5, 600); p1 = 0.1
fig, ax = plt.subplots(figsize=(5.2, 3.2))
ax.plot(x, (1 - p1) * stats.norm.pdf(x), 'k-', label=r'$\pi_0 f_0(x)$ (laminar)')
ax.plot(x, p1 * stats.norm.pdf(x, d), 'r--', label=r'$\pi_1 f_1(x)$ (turbulent)')
xs = d / 2 + np.log((1 - p1) / p1) / d
ax.axvline(xs, color='b', ls='-.', lw=1); ax.axvline(d / 2, color='g', ls=':', lw=1.2)
ax.text(xs + 0.1, 0.30, 'Bayes\nthreshold', color='b', fontsize=8); ax.text(d / 2 - 1.75, 0.30, 'equal-prior\nthreshold', color='g', fontsize=8)
ax.set_xlabel('probe statistic $x$ (in units of $\\sigma$)'); ax.set_ylabel('prior-weighted density'); ax.legend(loc='upper right')
fs.save(fig, 'ch22_bayes', params=dict(d=d, pi1=p1))
Pe = (1 - p1) * stats.norm.sf(xs) + p1 * stats.norm.cdf(xs - d)
Pe_eq = (1 - p1) * stats.norm.sf(d / 2) + p1 * stats.norm.cdf(-d / 2)
print('Bayes thr', xs, 'Pe', Pe, 'Pe at d/2', Pe_eq, 'always-laminar', p1)

# CRB
ns = np.unique(np.logspace(0.3, 3, 14).astype(int)); sig = 2.0; R = 4000
vm, vmed = [], []
for n in ns:
    X = rng.normal(5, sig, (R, n)); vm.append(X.mean(1).var()); vmed.append(np.median(X, 1).var())
fig, ax = plt.subplots(figsize=(4.8, 3.4))
ax.loglog(ns, sig ** 2 / ns, 'k-', label=r'CRB $\sigma^2/n$')
ax.loglog(ns, vm, 'ro', mfc='none', label='sample mean')
ax.loglog(ns, vmed, 'bs', mfc='none', label='sample median')
ax.loglog(ns, np.pi / 2 * sig ** 2 / ns, 'b--', lw=0.8, label=r'$\frac{\pi}{2}\sigma^2/n$')
ax.set_xlabel('number of samples $n$'); ax.set_ylabel(r'variance of estimate (m$^2$/s$^2$)'); ax.legend()
fs.save(fig, 'ch22_crb', params=dict(sigma=sig, reps=R))
print('eff median n=1000', (sig ** 2 / 1000) / vmed[-1])

# KL curvature
p = 0.3; dl = np.linspace(-0.25, 0.25, 201)
q = p + dl; Dk = p * np.log(p / q) + (1 - p) * np.log((1 - p) / (1 - q))
J = 1 / (p * (1 - p))
fig, ax = plt.subplots(figsize=(4.6, 3.2))
ax.plot(dl, Dk, 'k-', label=r'$D(\mathrm{Ber}(p)\,\|\,\mathrm{Ber}(p+\delta))$')
ax.plot(dl, 0.5 * J * dl ** 2, 'r--', label=r'$\frac{1}{2} J\delta^2$')
ax.set_xlabel(r'parameter shift $\delta$'); ax.set_ylabel('nats'); ax.set_ylim(0, 0.6); ax.legend(loc='upper center')
fs.save(fig, 'ch22_klcurv', params=dict(p=p))
print('J', J)

# ML = KL projection (discretised Gaussian family, 8 bins)
edges = np.arange(-4, 5); K = len(edges) - 1
def pm(mu, s=1.0): c = stats.norm.cdf(edges, mu, s); return np.diff(c) / (c[-1] - c[0])
X = rng.normal(0.7, 1.0, 60); cnt, _ = np.histogram(X, edges); ph = cnt / cnt.sum()
mus = np.linspace(-1, 2.5, 300)
nll = np.array([-(ph * np.log(pm(m))).sum() for m in mus])
kl = np.array([(ph[ph > 0] * np.log(ph[ph > 0] / pm(m)[ph > 0])).sum() for m in mus])
Hh = -(ph[ph > 0] * np.log(ph[ph > 0])).sum()
fig, ax = plt.subplots(figsize=(4.8, 3.3))
ax.plot(mus, nll, 'k-', label='average negative log-likelihood'); ax.plot(mus, kl, 'r--', label=r'$D(\hat P\,\|\,P_\mu)$')
ax.axhline(Hh, color='b', ls=':', label=r'$H(\hat P)$')
ax.axvline(mus[kl.argmin()], color='g', ls='-.', lw=0.8)
ax.set_xlabel(r'model mean $\mu$ ($\sigma$ fixed)'); ax.set_ylabel('nats per sample'); ax.legend()
fs.save(fig, 'ch22_mlkl', params=dict(n=60))
print('ML mu', mus[kl.argmin()], 'max diff nll-kl-H', np.abs(nll - kl - Hh).max())

# max-ent dice
ks = np.arange(1, 7)
def mean_of(l): w = np.exp(-l * ks); return (w * ks).sum() / w.sum()
fig, ax = plt.subplots(figsize=(4.8, 3.2)); w = 0.26
for i, (m, c) in enumerate(zip([2.5, 3.5, 4.5], 'rkb')):
    l = optimize.brentq(lambda l: mean_of(l) - m, -5, 5); pr = np.exp(-l * ks); pr /= pr.sum()
    ax.bar(ks + (i - 1) * w, pr, w, color=c, alpha=0.75, label=f'mean {m} ($\\lambda={l:.3f}$)')
    print('dice', m, l, pr.round(3), 'H bits', -(pr * np.log2(pr)).sum())
ax.set_xlabel('face $k$'); ax.set_ylabel('maximum-entropy probability'); ax.legend(fontsize=8)
fs.save(fig, 'ch22_dice', params=dict(means=[2.5, 3.5, 4.5]))

# simplex: I-projection and m-projection
def tern(P): return np.array([P[1] + 0.5 * P[2], np.sqrt(3) / 2 * P[2]])
def kld(P, Q): return float((P * np.log(P / Q)).sum())
Q = np.array([0.15, 0.25, 0.60]); g = np.array([-1., 0., 1.]); c = -0.35
# linear family: E[g]=c, P in simplex -> param by P2
def lin(t):  # t=P[1]; P0,P2 solve P2-P0=c, P0+P2=1-t
    s = 1 - t; P2 = (s + c) / 2; P0 = s - P2; return np.array([P0, t, P2])
ts = np.linspace(0.0, 0.65, 200); Lp = np.array([lin(t) for t in ts]); Lp = Lp[(Lp > 0).all(1)]
tstar = optimize.minimize_scalar(lambda t: kld(lin(t), Q), bounds=(0.01, 0.6), method='bounded').x
Ps = lin(tstar)
chk = [(kld(lin(t), Q), kld(lin(t), Ps) + kld(Ps, Q)) for t in (0.1, 0.3, 0.5)]
print('Pythagoras (I-proj)', chk, 'Pstar', Ps)
th = np.linspace(-3, 3, 300); Ef = np.array([Q * np.exp(t * g) / (Q * np.exp(t * g)).sum() for t in th])
# find theta* with Ef at Ps
tt = optimize.brentq(lambda t: ((Q * np.exp(t * g)) / (Q * np.exp(t * g)).sum() * g).sum() - c, -5, 5)
print('theta*', tt, 'on e-family:', (Q * np.exp(tt * g) / (Q * np.exp(tt * g)).sum()), Ps)
# m-projection of a point R onto e-family  (moment matching)
R = np.array([0.55, 0.30, 0.15]); mR = (R * g).sum()
tm = optimize.brentq(lambda t: ((Q * np.exp(t * g)) / (Q * np.exp(t * g)).sum() * g).sum() - mR, -8, 8)
Pm = Q * np.exp(tm * g); Pm /= Pm.sum()
chk2 = []
for th_ in (-1.5, 0.5, 2.0):
    Pt = Q * np.exp(th_ * g); Pt /= Pt.sum(); chk2.append((kld(R, Pt), kld(R, Pm) + kld(Pm, Pt)))
print('Pythagoras (m-proj)', chk2)
fig, ax = plt.subplots(figsize=(5.0, 4.4))
V = np.array([[0, 0], [1, 0], [0.5, np.sqrt(3) / 2]]); ax.plot(*np.vstack([V, V[0]]).T, 'k-', lw=0.8)
gx, gy = np.meshgrid(np.linspace(0.005, 0.995, 400), np.linspace(0.005, 0.86, 400))
p2 = gy / (np.sqrt(3) / 2); p1_ = gx - 0.5 * p2; p0 = 1 - p1_ - p2; m = (p0 > 1e-3) & (p1_ > 1e-3) & (p2 > 1e-3)
Dm = np.full(gx.shape, np.nan); Dm[m] = p0[m] * np.log(p0[m] / Q[0]) + p1_[m] * np.log(p1_[m] / Q[1]) + p2[m] * np.log(p2[m] / Q[2])
cs = ax.contour(gx, gy, Dm, levels=[0.05, 0.1, 0.2, 0.4, 0.8], colors='0.65', linewidths=0.7)
ax.plot(*np.array([tern(P) for P in Lp]).T, 'r--', label=r'linear family $\{E_P[g]=c\}$')
ax.plot(*np.array([tern(P) for P in Ef]).T, 'b-.', label=r'exponential family through $Q$')
for P, nm, col, off in [(Q, '$Q$', 'k', (-0.07, 0.0)), (Ps, r'$P^\star$', 'r', (0.02, 0.02)), (R, '$R$', 'g', (0.02, 0.0)), (Pm, r'$P_m$', 'm', (0.02, 0.025))]:
    ax.plot(*tern(P), 'o', color=col, ms=4); ax.text(tern(P)[0] + off[0], tern(P)[1] + off[1], nm, color=col)
ax.set_aspect('equal'); ax.set_xlim(-0.03, 1.03); ax.set_ylim(-0.03, 0.9); ax.set_xlabel('barycentric coordinate'); ax.set_ylabel('barycentric coordinate')
ax.legend(loc='upper right', fontsize=7.5)
fs.save(fig, 'ch22_simplex', params=dict(Q=Q.tolist(), c=c))

# IPF
n = 8; i = np.arange(n); Q0 = np.exp(-(i[:, None] - i[None, :]) ** 2 / (2 * 1.5 ** 2)); Q0 /= Q0.sum()
r = stats.norm.pdf(i, 3, 1.2); r /= r.sum(); cc = stats.norm.pdf(i, 4.5, 2.0); cc /= cc.sum()
P = Q0.copy(); Pstar = None; hist = []; Ps_list = []
for it in range(200):
    P = P * (r / P.sum(1))[:, None]; Ps_list.append(P.copy()); P = P * (cc / P.sum(0))[None, :]; Ps_list.append(P.copy())
Pstar = Ps_list[-1]
dk = [kld(Pk, Pstar) for Pk in Ps_list[:-1] if True]
dq = kld(Pstar, Q0)
fig, ax = plt.subplots(figsize=(4.8, 3.3))
ax.semilogy(np.arange(1, len(dk) + 1), dk, 'k-o', ms=2.5, markevery=3)
ax.set_xlim(0, 40); ax.set_ylim(1e-12, 1); ax.set_xlabel('half-step (odd: rows scaled, even: columns)'); ax.set_ylabel(r'$D(P_k\,\|\,P^\star)$ (nats)')
fs.save(fig, 'ch22_ipf', params=dict(n=n))
print('IPF D(P*||Q0)', dq, 'iters to 1e-6:', next(k for k, v in enumerate(dk) if v < 1e-6) + 1, 'marg err', np.abs(Pstar.sum(1) - r).max())
# also check: P* minimises D(P||Q0) subject to marginals -> P* = a_i b_j Q0_ij (by construction)

# EM Gaussian mixture
n = 1500; z = rng.random(n) < 0.25
xdat = np.where(z, rng.normal(3.0, 1.3, n), rng.normal(0.0, 0.6, n))
mu = np.array([-1., 1.]); sg = np.array([1., 1.]); pi = np.array([.5, .5]); ll = []
for it in range(60):
    dens = pi * stats.norm.pdf(xdat[:, None], mu, sg); ll.append(np.log(dens.sum(1)).mean()); rsp = dens / dens.sum(1, keepdims=True)
    Nk = rsp.sum(0); pi = Nk / n; mu = (rsp * xdat[:, None]).sum(0) / Nk; sg = np.sqrt((rsp * (xdat[:, None] - mu) ** 2).sum(0) / Nk)
fig, axs = plt.subplots(1, 2, figsize=(8.2, 3.1))
xx = np.linspace(-3, 8, 400); axs[0].hist(xdat, 60, density=True, color='0.8')
axs[0].plot(xx, (pi * stats.norm.pdf(xx[:, None], mu, sg)).sum(1), 'k-', label='fitted mixture')
for k_, c_ in zip(range(2), 'rb'): axs[0].plot(xx, pi[k_] * stats.norm.pdf(xx, mu[k_], sg[k_]), c_ + '--', label=f'component {k_ + 1}')
axs[0].set_xlabel('$u$ (m/s)'); axs[0].set_ylabel('pdf'); axs[0].legend(fontsize=8)
axs[1].plot(np.arange(1, 61), ll, 'k-o', ms=2.5); axs[1].set_xlabel('EM iteration'); axs[1].set_ylabel('average log-likelihood (nats)')
fs.save(fig, 'ch22_em', params=dict(n=n))
print('EM', pi, mu, sg, 'monotone', np.all(np.diff(ll) > -1e-12), ll[0], ll[-1])
# Fisher metric Gaussian distance
def dist(m1, s1, m2, s2):  # hyperbolic: (mu/sqrt2, sigma)
    a = (m1 - m2) ** 2 / 2 + (s1 - s2) ** 2; b = 2 * s1 * s2
    return np.sqrt(2) * np.arccosh(1 + a / b)
print('Fisher dist (0,1)-(1,1)', dist(0, 1, 1, 1), '(0,1)-(0,2)', dist(0, 1, 0, 2), '(0,1)-(0,1.2)', dist(0, 1, 0, 1.2), 'KL sqrt(2KL)', np.sqrt(2 * (np.log(1.2) + 1 / 2.88 - .5)))
