"""comp1 batch figures: add/mul, Kesten, test regions, one/two-tailed power, NP trade-off vs DPI bound."""
import numpy as np, figstyle as fs
from scipy import stats, optimize
plt = fs.plt; LS = fs.LS; rng = np.random.default_rng(7)
# ---- 1. sums vs products of n=30 random factors (uniform 0.5..1.5)
n = 30; N = 200000; F = rng.uniform(0.5, 1.5, (N, n))
S = F.sum(1); P = F.prod(1); lnP = np.log(P)
m = -0.045228747557780766; v = 0.09478827939056353
fig, ax = plt.subplots(1, 3, figsize=(9.6, 3.0))
z = (S-S.mean())/S.std(); h, e = np.histogram(z, bins=60, range=(-4, 4), density=True); c = 0.5*(e[1:]+e[:-1])
ax[0].plot(c, h, 'k', label='sum of 30 factors'); ax[0].plot(c, stats.norm.pdf(c), 'r--', label='Gaussian'); ax[0].set_xlabel('standardised sum'); ax[0].set_ylabel('PDF'); ax[0].legend(loc='upper left',fontsize=7.5)
h, e = np.histogram(P, bins=80, range=(0, 1.5), density=True); c = 0.5*(e[1:]+e[:-1])
ax[1].plot(c, h, 'k', label='product of 30 factors'); ax[1].plot(c, stats.lognorm.pdf(c, s=np.sqrt(n*v), scale=np.exp(n*m)), 'r--', label='lognormal'); ax[1].set_xlabel('product $\\Pi_{30}$'); ax[1].set_ylabel('PDF'); ax[1].legend(loc='upper right',fontsize=7.5)
z = (lnP-n*m)/np.sqrt(n*v); h, e = np.histogram(z, bins=60, range=(-4, 4), density=True); c = 0.5*(e[1:]+e[:-1])
ax[2].plot(c, h, 'k', label='$\\ln\\Pi_{30}$ standardised'); ax[2].plot(c, stats.norm.pdf(c), 'r--', label='Gaussian'); ax[2].set_xlabel('standardised $\\ln\\Pi_{30}$'); ax[2].set_ylabel('PDF'); ax[2].legend(loc='upper left',fontsize=7.5); ax[0].set_ylim(0,0.62); ax[2].set_ylim(0,0.62)
fig.tight_layout(); fs.save(fig, 'ch20_comp_addmul', params=dict(n=n, N=N, factor='U(0.5,1.5)'))
print('skew of product', stats.skew(P), 'frac prod<1', (P < 1).mean())
# ---- 2. Kesten process tail
mm, s = -0.18, 0.3; kap = -2*mm/s**2; M = 1500000; x = np.ones(M)
for t in range(300): x = np.exp(mm+s*rng.standard_normal(M))*x+rng.uniform(0.5, 1.5, M)
xs = np.logspace(np.log10(2), np.log10(x.max()*0.5), 40); cc = np.array([(x > q).mean() for q in xs]); ok = cc > 3/M
q1, q2 = 30., 150.; sl = -np.log((x > q2).mean()/(x > q1).mean())/np.log(q2/q1)
print('kappa', kap, 'local slope 30-150', sl, 'p(>30)', (x > q1).mean(), 'p(>150)', (x > q2).mean(), 'median', np.median(x))
ln = stats.lognorm(s=np.std(np.log(x)), scale=np.median(x))
fig, ax = plt.subplots(figsize=(5.0, 3.3))
ax.loglog(xs[ok], cc[ok], 'k', label='simulated $x_n=A_nx_{n-1}+B_n$')
ax.loglog(xs, ln.sf(xs), 'b-.', label='lognormal, same median and log-spread')
ax.loglog(xs, (x > q1).mean()*(xs/q1)**(-kap), 'r--', label='$x^{-\\kappa}$, $\\kappa=%.0f$' % kap)
ax.set_xlabel('$x$'); ax.set_ylabel('$\\Pr(x_n>x)$'); ax.set_ylim(1e-7, 2); ax.legend(loc='lower left'); fs.save(fig, 'ch20_comp_kesten', params=dict(m=mm, s=s, M=M, steps=300))
# ---- 3. rejection regions in the plane (two samples)
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.6)); n0 = 350
X0 = rng.standard_normal((n0, 2)); X1m = rng.standard_normal((n0, 2))+1.0; X1v = 2*rng.standard_normal((n0, 2))
cth = stats.norm.isf(0.05)*np.sqrt(2); r2 = stats.chi2.isf(0.05, 2); print('c', cth, 'r2', r2, 'power mean', stats.norm.sf(stats.norm.isf(.05)-np.sqrt(2)), 'power var', stats.chi2.sf(r2/4, 2))
xx = np.linspace(-6, 6, 10); a = ax[0]; a.scatter(*X0.T, s=5, c='0.5', label='$H_0$'); a.scatter(*X1m.T, s=5, c='r', label='$H_1$: mean 1')
a.plot(xx, cth-xx, 'k-'); a.fill_between(xx, cth-xx, 8, color='b', alpha=0.08); a.text(2.6, 4.6, 'reject', color='b'); a.text(-5.7, -5.5, 'accept', color='k', bbox=dict(fc='w', ec='none', pad=1))
a = ax[1]; a.scatter(*X0.T, s=5, c='0.5', label='$H_0$'); a.scatter(*X1v.T, s=5, c='r', label='$H_1$: std 2'); t = np.linspace(0, 2*np.pi, 200)
a.plot(np.sqrt(r2)*np.cos(t), np.sqrt(r2)*np.sin(t), 'k-'); a.text(-5.7, -5.5, 'accept (inside)', color='k', bbox=dict(fc='w', ec='none', pad=1)); a.text(2.4, 4.6, 'reject', color='b')
for a in ax: a.set_xlim(-6, 6); a.set_ylim(-6, 6); a.set_aspect('equal'); a.set_xlabel('$x_1$'); a.set_ylabel('$x_2$'); a.legend(loc='lower center', bbox_to_anchor=(0.5, 1.0), ncol=2, markerscale=2)
fig.tight_layout(); fs.save(fig, 'ch22_comp_regions', params=dict(n=n0, alpha=0.05))
# ---- 4. power of one- and two-tailed z tests
d = np.linspace(-4, 4, 400); z1 = stats.norm.isf(0.05); z2 = stats.norm.isf(0.025)
fig, ax = plt.subplots(figsize=(5.0, 3.2)); ax.plot(d, stats.norm.sf(z1-d), 'k', label='right-tailed, $z>1.645$')
ax.plot(d, stats.norm.cdf(-z1-d), 'b-.', label='left-tailed, $z<-1.645$'); ax.plot(d, stats.norm.sf(z2-d)+stats.norm.cdf(-z2-d), 'r--', label='two-tailed, $|z|>1.960$')
ax.axhline(0.05, color='0.6', lw=0.8, ls=':'); ax.set_xlabel('standardised effect $\\delta=\\sqrt{n}(\\mu-\\mu_0)/\\sigma$'); ax.set_ylabel('probability of rejecting $H_0$'); ax.set_ylim(0, 1.45); ax.legend(loc='upper center', fontsize=8); fs.save(fig, 'ch22_comp_onetwo', params=dict(alpha=0.05))
# ---- 5. alpha-beta trade-off n=20 vs DPI bound
n = 20; ks = np.arange(n+2); A = stats.binom.sf(ks-1, n, .3); B = stats.binom.cdf(ks-1, n, .6)
def D(p, q): return p*np.log2(p/q)+(1-p)*np.log2((1-p)/(1-q))
D01 = n*(.3*np.log2(.3/.6)+.7*np.log2(.7/.4)); D10 = n*(.6*np.log2(.6/.3)+.4*np.log2(.4/.7))
al = np.linspace(1e-4, 0.9999, 600)
def bmin(a):
    f = lambda b: D(1-a, b)-D01
    return optimize.brentq(f, 1e-14, 1-a-1e-12) if D(1-a, 1-a-1e-12) < D01 or True else 0
bd = []
for a_ in al:
    lo, hi = 1e-300, 1-a_
    try: bd.append(optimize.brentq(lambda b: D(1-a_, b)-D01, 1e-300, hi-1e-12))
    except Exception: bd.append(np.nan)
bd = np.array(bd)
fig, ax = plt.subplots(figsize=(5.2, 3.4))
ax.semilogy(A, B, 'ko-', ms=3.5, label='likelihood-ratio tests, $n=20$ (thresholds $k$)')
ax.semilogy(al, bd, 'r--', label='bound from $nD(P_0\\|P_1)$ for any test')
ax.set_xlabel('false-alarm probability $\\alpha$'); ax.set_ylabel('miss probability $\\beta$'); ax.set_xlim(0, 1); ax.set_ylim(1e-4, 1.5); ax.legend(loc='upper right', fontsize=8); fs.save(fig, 'ch03_comp_tradeoff', params=dict(n=n, P0='Bern(0.3)', P1='Bern(0.6)'))
print('bound at alpha=.05', np.interp(.05, al, bd), 'D01', D01)
