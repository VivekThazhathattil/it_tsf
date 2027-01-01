import numpy as np, figstyle as fs
from scipy import stats, integrate, optimize, special
plt = fs.plt; LS = fs.LS
rng = np.random.default_rng(11)
# ---- N1 Pythagoras
Q = np.array([.5, .3, .2]); g = np.array([0., 1., 2.]); c = 1.4
def tilt(l): w = Q*np.exp(l*g); return w/w.sum()
lam = optimize.brentq(lambda l: tilt(l)@g-c, -5, 10); Ps = tilt(lam)
D = lambda P, R: float(np.sum(P[P > 0]*np.log2(P[P > 0]/R[P > 0])))
print('lambda', lam, 'P*', Ps, 'D(P*||Q)', D(Ps, Q), 'Q mean', Q@g)
# E={P: P@g=c}: P=(p0,p1,p2) with p1+2p2=c, sum=1 -> param p2
p2 = np.linspace(0.0, 0.7, 2001); p1 = c-2*p2; p0 = 1-p1-p2; ok = (p0 >= 0) & (p1 >= 0); p2, p1, p0 = p2[ok], p1[ok], p0[ok]
P = np.stack([p0, p1, p2], 1)
lhs = np.array([D(x, Q) for x in P]); rhs = np.array([D(x, Ps)+D(Ps, Q) for x in P])
print('max |D(P||Q)-D(P||P*)-D(P*||Q)| over line E:', np.abs(lhs-rhs).max(), 'min D(P||Q) on E', lhs.min(), 'at p2', p2[lhs.argmin()], Ps[2])
# convex set (half-space mean>=c) P inside
Pr = rng.dirichlet([1, 1, 1], 20000); inside = Pr@g >= c; Pr = Pr[inside]
l2 = np.array([D(x, Q) for x in Pr]); r2 = np.array([D(x, Ps)+D(Ps, Q) for x in Pr]); print('half-space: min(lhs-rhs)', (l2-r2).min(), 'n', len(Pr))
tri = lambda P: np.stack([P[:, 1]+0.5*P[:, 2], P[:, 2]*np.sqrt(3)/2], 1)
fig, (a1, a2) = plt.subplots(1, 2, figsize=(9, 3.6))
gx, gy = np.meshgrid(np.linspace(0, 1, 300), np.linspace(0, 1, 300)); G = np.stack([1-gx-gy, gx, gy], -1); msk = (G >= 1e-9).all(-1)
Dg = np.full(msk.shape, np.nan); GG = G[msk]; Dg[msk] = np.sum(GG*np.log2(GG/Q), 1)
X = gx+0.5*gy; Y = gy*np.sqrt(3)/2
cs = a1.contour(X, Y, Dg, levels=[0.05, 0.1, 0.2, 0.4, 0.8], colors='0.5', linewidths=0.8); a1.clabel(cs, fmt='%.2f', fontsize=7)
tt = tri(np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 0, 0.]])); a1.plot(tt[:, 0], tt[:, 1], 'k', lw=0.8)
tl = tri(P); a1.plot(tl[:, 0], tl[:, 1], 'r--', label=r'line $E$: mean $=1.4$'); a1.plot(*tri(Q[None])[0], 'bs', label='$Q$'); a1.plot(*tri(Ps[None])[0], 'ko', label=r'$P^*$')
a1.set_aspect('equal'); a1.set_xlabel('triangle coordinate $x$'); a1.set_ylabel('triangle coordinate $y$'); a1.legend(loc='upper left', fontsize=8)
a2.plot(rhs, lhs, 'k', label='points of $E$'); a2.plot([0, 1.1*rhs.max()], [0, 1.1*rhs.max()], 'r--', label='identity line'); a2.plot(r2[::20], l2[::20], 'b.', ms=3, label='half-space (mean at least 1.4)')
a2.set_xlabel(r'$D(P\|P^*)+D(P^*\|Q)$ (bit)'); a2.set_ylabel(r'$D(P\|Q)$ (bit)'); a2.legend(fontsize=8); plt.tight_layout(); fs.save(fig, 'ch02_more6_pythag', params=dict(Q=list(Q), c=c))
# ---- N2 AR(1) KL rate
def dq(p1, p2):
    s1, s2 = 1-p1**2, 1-p2**2; r = s1/s2
    return 0.5*(r-1-np.log(r))+(p1-p2)**2/(2*s2)
def dspec(p1, p2):
    w = np.linspace(-np.pi, np.pi, 200001); SP = (1-p1**2)/np.abs(1-p1*np.exp(-1j*w))**2; SQ = (1-p2**2)/np.abs(1-p2*np.exp(-1j*w))**2; r = SP/SQ
    return np.trapz(r-1-np.log(r), w)/(4*np.pi)
def mc(p1, p2, N=400000):
    w = rng.standard_normal(N); x = np.zeros(N); x[0] = w[0]
    for t in range(1, N): x[t] = p1*x[t-1]+np.sqrt(1-p1**2)*w[t]
    lp = stats.norm.logpdf(x[1:], p1*x[:-1], np.sqrt(1-p1**2)); lq = stats.norm.logpdf(x[1:], p2*x[:-1], np.sqrt(1-p2**2)); d = lp-lq; return d.mean(), d.std()/np.sqrt(len(d))
for p1, p2 in [(0.9, 0.8), (0.9, 0.5), (0.5, 0.9)]:
    print('phi', p1, p2, 'cond', dq(p1, p2), 'spec', dspec(p1, p2), 'MC', mc(p1, p2), 'bits', dq(p1, p2)/np.log(2))
T1, T2 = 1.0, 1.5; dts = np.logspace(-3, 1, 60)
Dr = np.array([dq(np.exp(-d/T1), np.exp(-d/T2)) for d in dts]); r = T2/T1; lim = 0.5*(r-1-np.log(r)); print('limit dt->0 per sample', lim, Dr[0], 'per unit time at dt=1e-3', Dr[0]/dts[0])
for d in [0.01, 0.1, 1, 3]: print('dt', d, 'D per sample', dq(np.exp(-d/T1), np.exp(-d/T2)), 'nats')
fig, (a1, a2) = plt.subplots(1, 2, figsize=(9, 3.3)); a1.semilogx(dts, Dr, 'k'); a1.axhline(lim, color='r', ls='--', label='limit for $\\Delta t\\to0$'); a1.set_xlabel(r'sampling interval $\Delta t/T_1$'); a1.set_ylabel('relative entropy per sample (nat)'); a1.legend()
w = np.linspace(0, np.pi, 400)
for p_, c_, l_ in [(0.9, 'k', LS[0]), (0.8, 'r', LS[1])]: a2.semilogy(w, (1-p_**2)/np.abs(1-p_*np.exp(-1j*w))**2, c_, ls=l_, label=r'$\phi=%.1f$' % p_)
a2.set_xlabel(r'angular frequency $\omega$ (rad per sample)'); a2.set_ylabel(r'spectrum $S(\omega)$'); a2.legend(); plt.tight_layout(); fs.save(fig, 'ch02_more6_gprocess')
# ---- N3 reverse Pinsker
eps = 0.01; etas = np.logspace(-9, np.log10(0.01), 80)
def Dd(P, R): return np.sum(P*np.log(P/R))/np.log(2)
res = []
for e in etas:
    P = np.array([1-eps, eps]); R = np.array([1-e, e]); tv = 0.5*np.abs(P-R).sum(); res.append((tv, Dd(P, R), Dd(R, P), 2*tv**2/np.log(2), np.log(1+4*tv**2/min(e, 1-e))/np.log(2)))
res = np.array(res)
for e in [1e-2*0.5, 1e-4, 1e-6, 1e-9]:
    P = np.array([1-eps, eps]); R = np.array([1-e, e]); tv = 0.5*np.abs(P-R).sum(); print('eta', e, 'TV', tv, 'D(P||Q)', Dd(P, R), 'D(Q||P)', Dd(R, P), 'Pinsker LB', 2*tv**2/np.log(2), 'upper', np.log(1+4*tv**2/e)/np.log(2))
assert (res[:, 1] >= res[:, 3]-1e-12).all() and (res[:, 1] <= res[:, 4]+1e-12).all()
fig, ax = plt.subplots(); ax.loglog(etas, res[:, 1], 'k', label=r'$D(P\|Q_\eta)$'); ax.loglog(etas, res[:, 2], 'r--', label=r'$D(Q_\eta\|P)$'); ax.loglog(etas, res[:, 0], 'b-.', label=r'total variation'); ax.loglog(etas, res[:, 3], 'c:', label='Pinsker lower bound'); ax.loglog(etas, res[:, 4], 'm', ls=LS[4], label='reverse (upper) bound')
ax.set_xlim(1e-9, 5e-3); ax.set_xlabel(r'tail probability $\eta$ of $Q_\eta$'); ax.set_ylabel('bit (TV is dimensionless)'); ax.legend(fontsize=8, loc='lower left'); fs.save(fig, 'ch02_more6_revpinsker', params=dict(eps=eps))
# ---- N4 exponentials
l1, l2_ = 5., 4.
Dexp = lambda a, b: np.log(a/b)+b/a-1
num = integrate.quad(lambda x: l1*np.exp(-l1*x)*(np.log(l1/l2_)-(l1-l2_)*x), 0, np.inf)[0]
xs = rng.exponential(1/l1, 2000000); mcD = np.mean(np.log(l1/l2_)-(l1-l2_)*xs); print('Dexp closed', Dexp(l1, l2_), 'quad', num, 'MC', mcD, 'bits/event', Dexp(l1, l2_)/np.log(2), 'per s nats', l1*Dexp(l1, l2_), 'poisson rate form', l1*np.log(l1/l2_)-l1+l2_, 'bits/s', l1*Dexp(l1, l2_)/np.log(2))
Dn = l1*Dexp(l1, l2_); Ts = np.array([5, 10, 20, 40, 80, 160, 320.])
# exact LRT for Poisson count: H1 rate l1 (events), H0 rate l2; false alarm 0.05 under H0 (rate l2): decide H1 if N>=k
for T in Ts:
    k = stats.poisson.isf(0.05, l2_*T)+1
    k = int(k)
    while stats.poisson.sf(k-1, l2_*T) > 0.05: k += 1
    beta = stats.poisson.cdf(k-1, l1*T); print('T', T, 'k', k, 'alpha', stats.poisson.sf(k-1, l2_*T), 'beta', beta, '-ln(beta)/T', -np.log(beta)/T, 'D', Dn)
betas = []; 
for T in np.linspace(2, 400, 200):
    k = int(stats.poisson.isf(0.05, l2_*T))
    while stats.poisson.sf(k-1, l2_*T) > 0.05: k += 1
    while k > 0 and stats.poisson.sf(k-2, l2_*T) <= 0.05: k -= 1
    betas.append((T, -np.log(stats.poisson.cdf(k-1, l1*T))/T))
betas = np.array(betas)
fig, ax = plt.subplots(); ax.plot(betas[:, 0], betas[:, 1], 'k', label=r'$-\ln\beta/T$ (exact Poisson test)'); Dst = l2_*np.log(l2_/l1)-l2_+l1; print('Stein exponent D(P0||P1) per s', Dst); ax.axhline(Dst, color='r', ls='--', label=r'Stein limit %.4f nat/s' % Dst)
ax.set_ylim(0.04,0.115); ax.set_xlabel('observation time $T$ (s)'); ax.set_ylabel('miss exponent per second (nat/s)'); ax.legend(loc='lower right'); fs.save(fig, 'ch02_more6_poisson', params=dict(l1=l1, l2=l2_))
# ---- I1 cross entropy / logistic
beta0 = 2.0; N = 200000; x = rng.standard_normal(N); pr = 1/(1+np.exp(-beta0*x)); y = (rng.random(N) < pr).astype(float)
xg = np.linspace(-8, 8, 40001); wg = stats.norm.pdf(xg)
hc = lambda p: -(p*np.log(p)+(1-p)*np.log(1-p))
Hc = np.trapz(wg*hc(1/(1+np.exp(-beta0*xg))), xg); print('H(Y|X) nats', Hc, 'bits', Hc/np.log(2))
def ce(b): z = b*x; return np.mean(np.logaddexp(0, z)-y*z)
bs = np.linspace(0, 5, 101); cev = np.array([ce(b) for b in bs]); res_ = optimize.minimize_scalar(ce, bounds=(0, 6), method='bounded'); bh = res_.x
print('fitted beta', bh, 'CE at fit', res_.fun, 'CE at 0', ce(0), 'ln2', np.log(2))
Dex = np.trapz(wg*np.array([ (lambda p, q: p*np.log(p/q)+(1-p)*np.log((1-p)/(1-q)))(1/(1+np.exp(-beta0*u)), 1/(1+np.exp(-bh*u))) for u in xg]), xg); print('expected excess D(P_Y|X || Q_Y|X) at fit', Dex)
print('perplexity 2^CE bits', np.exp(res_.fun), 'floor', np.exp(Hc))
fig, ax = plt.subplots(); ax.plot(bs, cev, 'k', label='cross-entropy (training data)'); ax.axhline(Hc, color='r', ls='--', label=r'floor $H(Y|X)=%.3f$ nat' % Hc); ax.axvline(beta0, color='b', ls='-.', label=r'true $\beta=2$'); ax.plot(bh, res_.fun, 'ko')
ax.set_xlabel(r'model slope $\hat\beta$'); ax.set_ylabel('cross-entropy loss (nat per label)'); ax.legend(); fs.save(fig, 'ch02_more6_crossent', params=dict(beta=beta0, N=N))
# ---- I2 importance sampling
n = 20; a = 2.0; exact = stats.gamma.sf(n*a, n); I = a-1-np.log(a); print('exact', exact, 'rate', I, '-ln P/n', -np.log(exact)/n, 'D(Exp(mean a)||Exp(1))', Dexp(1/a, 1.))
M = 10**5; xs = rng.exponential(1, (M, n)); naive = (xs.mean(1) >= a); pn = naive.mean(); print('naive hits', naive.sum(), 'est', pn, 'rel err theory', np.sqrt((1-exact)/(exact*M)))
def isest(m, M=10**5, seed=0):
    r = np.random.default_rng(seed); xs = r.exponential(m, (M, n)); S = xs.sum(1); lw = -S+S/m+n*np.log(m)  # f/g with f=exp(-x), g=exp(-x/m)/m
    w = np.exp(lw)*(S/n >= a); return w.mean(), w.std()/np.sqrt(M)
for m in [1.0, 1.5, 2.0, 2.5, 3.0, 4.0]:
    e, s = isest(m); print('tilt mean', m, 'est', e, 'rel std err', s/exact if e > 0 else None, 'rel err vs exact', abs(e-exact)/exact)
ms = np.linspace(1.2, 4, 15); rel = np.array([isest(m, 40000, 3)[1]/exact for m in ms])
fig, ax = plt.subplots(); ax.semilogy(ms, rel, 'ko-'); ax.axhline(np.sqrt((1-exact)/(exact*4e4)), color='r', ls='--', label='plain Monte Carlo, same $M$'); ax.axvline(a, color='b', ls='-.', label='tilt to the event ($m=a=2$)')
ax.set_xlabel('mean $m$ of the sampling exponential'); ax.set_ylabel('relative standard error ($M=4\\times10^4$)'); ax.legend(loc='lower right'); fs.save(fig, 'ch02_more6_isample', params=dict(n=n, a=a))
