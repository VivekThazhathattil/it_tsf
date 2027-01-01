"""ch22 round-6 figures: Kalman filter, interval coverage, KDE bandwidth, importance sampling ESS, p-values, curse of dimensionality."""
import numpy as np, figstyle as fs
from scipy import stats
plt = fs.plt; rng = np.random.default_rng(22)
# (A) scalar Kalman: x_{t+1}=a x_t + w (Q), y_t = x_t + v (R)
print('--- A Kalman'); a, Qn, Rn = 0.95, 0.1, 1.0
P = 1.0; Ps = []; Ks = []; gains = []
for t in range(40):
    Pp = a*a*P+Qn; K = Pp/(Pp+Rn); Pn = (1-K)*Pp; gains.append(0.5*np.log2(Pp/Pn)); Ps.append(Pn); Ks.append(K); P = Pn
# steady state
Pinf = P; Kinf = Ks[-1]; print('steady posterior var %.4f gain K %.4f  info gain per step %.4f bit' % (Pinf, Kinf, gains[-1]))
# solve Riccati analytically: Pp^2 ... check
Pp = a*a*Pinf+Qn; print('prior var %.4f; check P=Pp R/(Pp+R): %.4f' % (Pp, Pp*Rn/(Pp+Rn)))
# simulation: compare Kalman, raw measurement, fixed-gain exponential average
T = 200000; x = np.zeros(T); y = np.zeros(T)
for t in range(1, T): x[t] = a*x[t-1]+np.sqrt(Qn)*rng.standard_normal()
y = x+np.sqrt(Rn)*rng.standard_normal(T)
xh = np.zeros(T); xk = 0.; xe = 0.; ek = []; ee = []
for t in range(T):
    pred = a*xk; xk = pred+Kinf*(y[t]-pred); ek.append(xk-x[t])
    xe = 0.5*xe+0.5*y[t]; ee.append(xe-x[t])
print('MSE raw measurement %.4f ; Kalman %.4f (theory %.4f) ; exp average (0.5) %.4f' % (np.var(y-x), np.var(ek[1000:]), Pinf, np.var(ee[1000:])))
sig2x = Qn/(1-a*a); print('prior stationary var %.3f ; info from measurement alone 0.5 log2(1+sigx2/R) = %.3f bit; steady info gain per step %.3f' % (sig2x, 0.5*np.log2(1+sig2x/Rn), gains[-1]))
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.2)); tt = np.arange(200); ax[0].plot(tt, x[:200], 'k-', label='true $x_t$'); ax[0].plot(tt, y[:200], 'c.', ms=3, label='measurement'); ax[0].plot(tt, np.array(ek[:200])+x[:200], 'r--', label='Kalman estimate'); ax[0].set_xlabel('time step $t$'); ax[0].set_ylabel('state'); ax[0].legend(fontsize=8)
ax[1].plot(range(40), Ps, 'ko-', ms=3, label='posterior variance $P_t$'); ax[1].axhline(Rn, color='c', ls=':', label='measurement variance'); ax[1].plot(range(40), Ks, 'r^--', ms=3, label='gain $K_t$'); ax[1].set_xlabel('time step $t$'); ax[1].set_ylabel('variance, gain'); ax[1].legend(fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch22_more6_kalman', params=dict(a=a, Q=Qn, R=Rn))
# (B) interval coverage for binomial n=20
print('--- B coverage'); n = 20; ps = np.linspace(0.005, 0.995, 991); ks = np.arange(n+1); z = 1.959964
phat = ks/n; wald = (phat-z*np.sqrt(phat*(1-phat)/n), phat+z*np.sqrt(phat*(1-phat)/n))
cen = (phat+z*z/(2*n))/(1+z*z/n); half = z/(1+z*z/n)*np.sqrt(phat*(1-phat)/n+z*z/(4*n*n)); wil = (cen-half, cen+half)
cp_lo = np.where(ks > 0, stats.beta.ppf(0.025, ks, n-ks+1), 0.); cp_hi = np.where(ks < n, stats.beta.ppf(0.975, ks+1, n-ks), 1.)
def cover(lo, hi): 
    out = []
    for p in ps: pm = stats.binom.pmf(ks, n, p); out.append(np.sum(pm*((lo <= p) & (p <= hi))))
    return np.array(out)
cw, cwi, ccp = cover(*wald), cover(*wil), cover(cp_lo, cp_hi)
for nm, c in [('Wald', cw), ('Wilson', cwi), ('Clopper-Pearson', ccp)]: print('%s: mean cover %.4f, min %.4f (at p=%.3f), fraction of p with cover<0.93: %.3f' % (nm, c.mean(), c.min(), ps[c.argmin()], np.mean(c < 0.93)))
for p in [0.05, 0.1, 0.3, 0.5]: i = np.argmin(abs(ps-p)); print('p=%.2f Wald %.4f Wilson %.4f CP %.4f' % (p, cw[i], cwi[i], ccp[i]))
k0 = 1; print('k=1 of 20: Wald (%.4f,%.4f) Wilson (%.4f,%.4f) CP (%.4f,%.4f)' % (wald[0][k0], wald[1][k0], wil[0][k0], wil[1][k0], cp_lo[k0], cp_hi[k0]))
k0 = 0; print('k=0 of 20: Wald (%.4f,%.4f) Wilson (%.4f,%.4f) CP (%.4f,%.4f)' % (wald[0][k0], wald[1][k0], wil[0][k0], wil[1][k0], cp_lo[k0], cp_hi[k0]))
fig, ax = plt.subplots(figsize=(5.2, 3.3)); ax.plot(ps, cw, 'k-', lw=.8, label='Wald'); ax.plot(ps, cwi, 'r--', lw=.8, label='Wilson'); ax.plot(ps, ccp, 'b-.', lw=.8, label='Clopper--Pearson'); ax.axhline(0.95, color='gray', lw=.6)
ax.set_ylim(0.6, 1.0); ax.set_xlabel('true success probability $p$'); ax.set_ylabel('actual coverage'); ax.legend(fontsize=8, loc='lower right'); fig.tight_layout(); fs.save(fig, 'ch22_more6_coverage', params=dict(n=n))
# (C) KDE bandwidth
print('--- C KDE'); N = 200
def ise(h, dens, sample, grid, true):
    est = np.mean(np.exp(-0.5*((grid[:, None]-sample[None, :])/h)**2), axis=1)/(h*np.sqrt(2*np.pi)); return np.trapezoid((est-true)**2, grid)
grid = np.linspace(-8, 8, 801); tg = stats.norm.pdf(grid); hs = np.logspace(-1.4, 0.4, 25)
mise = [np.mean([ise(h, None, rng.standard_normal(N), grid, tg) for _ in range(60)]) for h in hs]
hopt = hs[np.argmin(mise)]; sil = 1.06*N**(-0.2); amise_h = (1/(2*np.sqrt(np.pi)*(3/(8*np.sqrt(np.pi)))*N))**0.2
print('N=%d Gaussian: MISE-min at h=%.3f (grid), Silverman 1.06 N^-1/5 = %.3f ; exact AMISE opt = %.3f; MISE(opt)=%.5f' % (N, hopt, sil, amise_h, min(mise)))
# bimodal
Rb = lambda m: np.where(rng.random(m) < 0.5, -2, 2)+0.7*rng.standard_normal(m)
tb = 0.5*stats.norm.pdf(grid, -2, .7)+0.5*stats.norm.pdf(grid, 2, .7)
miseb = [np.mean([ise(h, None, Rb(N), grid, tb) for _ in range(60)]) for h in hs]; hb = hs[np.argmin(miseb)]; sd = np.sqrt(0.7**2+4)
print('bimodal: sd %.3f Silverman(normal ref) h=%.3f, MISE at it %.5f; best h=%.3f MISE %.5f' % (sd, 1.06*sd*N**-.2, np.interp(1.06*sd*N**-.2, hs, miseb), hb, min(miseb)))
fig, ax = plt.subplots(figsize=(5.2, 3.3)); ax.loglog(hs, mise, 'ko-', ms=3, label='Gaussian data'); ax.loglog(hs, miseb, 'r^--', ms=3, label='bimodal data'); ax.axvline(sil, color='k', ls=':', lw=.8); ax.axvline(1.06*sd*N**-.2, color='r', ls=':', lw=.8)
ax.set_xlabel('bandwidth $h$'); ax.set_ylabel('mean integrated squared error'); ax.legend(fontsize=8); fig.tight_layout(); fs.save(fig, 'ch22_more6_kde', params=dict(N=N))
# (D) importance sampling and ESS: target N(0,1), proposal N(mu,1)
print('--- D ESS'); n = 10000; rows = []
for mu in [0, 0.5, 1, 2, 3]:
    ess = []; 
    for _ in range(200):
        xs = rng.standard_normal(n)+mu; w = np.exp(-0.5*xs**2+0.5*(xs-mu)**2); ess.append(w.sum()**2/np.sum(w**2)/n)
    print('mu=%.1f: ESS/n sim %.4f ; exp(-mu^2) = %.4f ; 1/(1+chi2)=%.4f ; KL=%.3f nat' % (mu, np.mean(ess), np.exp(-mu**2), 1/np.exp(mu**2), mu**2/2)); rows.append((mu, np.mean(ess)))
# tail probability P(X>4) with proposals N(m,1) shifted, and N(0,s^2)
print('tail P(X>4)=%.4e' % stats.norm.sf(4))
for name, f in [('plain MC', None), ('shift N(4,1)', (4, 1.)), ('N(0,0.7^2) (too narrow)', (0, .7)), ('N(0,1.5^2)', (0, 1.5)), ('N(4,0.5^2)', (4, 0.5))]:
    est = []; esss = []
    for _ in range(300):
        if f is None: xs = rng.standard_normal(n); est.append(np.mean(xs > 4)); esss.append(1.0)
        else:
            m, s = f; xs = m+s*rng.standard_normal(n); w = stats.norm.pdf(xs)/stats.norm.pdf(xs, m, s); est.append(np.mean(w*(xs > 4))); esss.append(w.sum()**2/np.sum(w**2)/n)
    est = np.array(est); print('%-28s mean %.3e rel.std %.3f  mean ESS/n %.4f' % (name, est.mean(), est.std()/stats.norm.sf(4), np.mean(esss)))
mus = np.linspace(0, 3, 31); fig, ax = plt.subplots(figsize=(5.2, 3.3)); ax.semilogy(mus, np.exp(-mus**2), 'k-', label='$e^{-\\mu^2}=e^{-2D}$'); ax.semilogy([r[0] for r in rows], [r[1] for r in rows], 'ro', label='simulation, $n=10^4$')
ax.set_xlabel('proposal mean shift $\\mu$'); ax.set_ylabel('ESS$/n$'); ax.legend(fontsize=8); fig.tight_layout(); fs.save(fig, 'ch22_more6_ess', params=dict(n=n))
# (E) p-values
print('--- E p-values'); M = 200000; nn = 20; d = 0.64
g1 = rng.standard_normal((M, nn)); g2 = rng.standard_normal((M, nn))
p0 = stats.ttest_ind(g1, g2, axis=1).pvalue; p1 = stats.ttest_ind(g1+d, g2, axis=1).pvalue
print('under H0: fraction p<0.05 %.4f, p<0.01 %.4f, mean p %.3f ; under H1 (d=0.64,n=20): power %.4f' % (np.mean(p0 < .05), np.mean(p0 < .01), p0.mean(), np.mean(p1 < .05)))
pw = np.mean(p1 < .05)
for pi0 in [0.5, 0.9, 0.99]: print('prior P(H0)=%.2f: P(H0 | p<0.05) = %.3f' % (pi0, 0.05*pi0/(0.05*pi0+pw*(1-pi0))))
sel0 = (p0 > .04) & (p0 < .05); sel1 = (p1 > .04) & (p1 < .05); print('density near p in (0.04,0.05): H0 %.4f  H1 %.4f ; ratio of densities H1/H0 = %.3f' % (sel0.mean(), sel1.mean(), sel1.mean()/sel0.mean()))
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.1)); ax[0].hist(p0, bins=20, range=(0, 1), color='0.6', edgecolor='k'); ax[0].set_xlabel('$p$-value, no effect'); ax[0].set_ylabel('count (of $2\\times10^5$)')
ax[1].hist(p1, bins=20, range=(0, 1), color='0.6', edgecolor='r'); ax[1].set_xlabel('$p$-value, effect size $0.64$'); ax[1].set_ylabel('count')
fig.tight_layout(); fs.save(fig, 'ch22_more6_pvalue', params=dict(n=nn, d=d))
# (F) curse of dimensionality
print('--- F curse'); Np = 1000; rows = []
for dd in [1, 2, 5, 10, 20, 50, 100, 500, 1000]:
    X = rng.random((Np, dd)); q = rng.random(dd); dist = np.sqrt(((X-q)**2).sum(1)); rows.append((dd, dist.min()/dist.max(), dist.std()/dist.mean()))
    print('d=%4d: dmin/dmax %.3f  relative spread %.3f' % rows[-1])
from scipy.special import gammaln
vol = lambda d: np.exp((d/2)*np.log(np.pi)-gammaln(d/2+1))
print('unit-ball volume / cube [-1,1]^d volume:', {d: vol(d)/2**d for d in [2, 3, 5, 10, 20]})
print('fraction of unit-ball volume within radius 0.9:', {d: 0.9**d for d in [2, 10, 50, 100]})
print('samples to fill: 10 bins per axis, d=3: %d, d=6: %d, d=10: %.0e' % (10**3, 10**6, 10**10))
fig, ax = plt.subplots(figsize=(5.2, 3.3)); ax.semilogx([r[0] for r in rows], [r[1] for r in rows], 'ko-', label='$d_{\\min}/d_{\\max}$'); ax.semilogx([r[0] for r in rows], [r[2] for r in rows], 'r^--', label='spread $\\sigma_d/\\bar d$')
ax.set_xlabel('dimension $d$'); ax.set_ylabel('ratio'); ax.legend(fontsize=8); fig.tight_layout(); fs.save(fig, 'ch22_more6_curse', params=dict(N=Np))
