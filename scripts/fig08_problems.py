from figstyle import *
from scipy.stats import binom, norm
from scipy.special import gammaln
from scipy.optimize import brentq
rng = np.random.default_rng(8)
h2 = lambda p: -p*np.log2(p)-(1-p)*np.log2(1-p)
# ---- (1) typical set, n=25, p=0.6
n, p, eps = 25, .6, .1
ks = np.arange(n+1); H = h2(p); pk = binom.pmf(ks, n, p); lp = -(ks*np.log2(p)+(n-ks)*np.log2(1-p))/n
fig, ax = plt.subplots(1, 2, figsize=(6.6, 2.9))
typ = np.abs(lp-H) < eps; Bset = ks >= 13
ax[0].bar(ks, pk, color='0.8', edgecolor='k', lw=.4)
ax[0].bar(ks[typ], pk[typ], color='none', edgecolor='r', lw=1.2, hatch='///', label=r'$A_\epsilon^{(n)}$: $k=11,\dots,19$')
ax[0].bar(ks[Bset], pk[Bset], color='none', edgecolor='b', lw=1.2, hatch='\\\\\\', label=r'$B_\delta^{(n)}$: $k\geq 12$ (partly)')
ax[0].set_xlabel(r'number of ones $k$'); ax[0].set_ylabel(r'$\Pr\{K=k\}$'); ax[0].set_xlim(-.5, 25.5); ax[0].set_ylim(0,.27); ax[0].legend(loc='upper left', fontsize=7)
ax[1].plot(ks, lp, 'k-o', ms=3); ax[1].axhline(H, color='r'); ax[1].axhline(H+eps, color='r', ls='--'); ax[1].axhline(H-eps, color='r', ls='--')
ax[1].set_xlabel(r'number of ones $k$'); ax[1].set_ylabel(r'$-n^{-1}\log_2 p(x^n)$ [bits]'); ax[1].set_xlim(0, 25)
ax[1].text(1, H+.03, r'$H(X)$', color='r', fontsize=8)
fig.tight_layout(); save(fig, 'ch08_typical', params=dict(n=n, p=p, eps=eps))
# ---- (2) cake
fig, ax = plt.subplots(figsize=(5.2, 3.2)); N = 400; I = np.log2(2/3)*.75+np.log2(.6)*.25
for r in range(6):
    f = np.where(rng.random(N) < .75, 2/3, .6); ax.plot(np.arange(1, N+1), np.cumsum(np.log2(f))/np.arange(1, N+1), color=['k', 'b', 'c', 'm', 'g', '0.5'][r], lw=.8, ls=LS[r % 4])
ax.axhline(I, color='r', lw=1.6, label=r'$\mathbb{E}\log_2 F=-0.623$'); ax.axhline(np.log2(.65), color='r', ls='--', label=r'$\log_2\mathbb{E}F=-0.621$')
ax.set_xlabel(r'number of cuts $n$'); ax.set_ylabel(r'$\frac{1}{n}\log_2 S_n$'); ax.set_xlim(0, N); ax.set_ylim(-0.75, -0.5); ax.legend(loc='lower right')
save(fig, 'ch08_cake', params=dict(N=N, paths=6))
# ---- (3) Gaussian hypothesis testing and KL of variances
fig, ax = plt.subplots(1, 2, figsize=(6.6, 2.9)); Dl = 2.
x = np.linspace(-8, 8, 400)
ax[0].plot(x, norm.pdf(x, -Dl**2/2, Dl), 'b-', label=r'$H_0$'); ax[0].plot(x, norm.pdf(x, Dl**2/2, Dl), 'r--', label=r'$H_1$'); ax[0].axvline(0, color='k', lw=.6)
ax[0].set_xlabel(r'log-likelihood ratio $\ell(X)$ [nats]'); ax[0].set_ylabel('density'); ax[0].legend(); ax[0].set_xlim(-8, 8)
ax[0].text(.3, .02, r'$P_e=Q(\Delta/2)$', fontsize=8)
r = np.logspace(-2, 2, 400); ax[1].semilogx(r, .5*(r-1-np.log(r)), 'r-', label=r'$D_{12}$')
ax[1].semilogx(r, .5*(1/r-1+np.log(r)), 'b--', label=r'$D_{21}$'); ax[1].set_ylim(0, 3); ax[1].set_xlim(.01, 100)
ax[1].set_xlabel(r'$\sigma_1^2/\sigma_2^2$'); ax[1].set_ylabel('relative entropy [nats]'); ax[1].legend(loc='upper center')
fig.tight_layout(); save(fig, 'ch08_gauss', params=dict(Delta=Dl))
# ---- (4) die with mean 5
i = np.arange(1, 7); b = brentq(lambda b: (i*np.exp(b*i)).sum()/np.exp(b*i).sum()-5, 0, 5); P = np.exp(b*i); P /= P.sum()
fig, ax = plt.subplots(figsize=(5.2, 3.0)); w = .27
ax.bar(i-w, P, w, color='r', edgecolor='k', lw=.4, label=r'$P^*\propto e^{\beta i}$, $D=0.612$ bits')
ax.bar(i, [.2, 0, 0, 0, 0, .8], w, color='b', edgecolor='k', lw=.4, hatch='//', label=r'80 sixes, 20 ones, $D=1.863$')
ax.bar(i+w, [0, 0, 0, .33, .34, .33], w, color='0.7', edgecolor='k', lw=.4, hatch='..', label=r'33/34/33 on 4,5,6, $D=1.000$')
ax.set_xlabel('face $i$'); ax.set_ylabel('probability'); ax.legend(loc='upper left', fontsize=7.5); ax.set_ylim(0, 1.0)
save(fig, 'ch08_die', params=dict(beta=b))
# ---- (5) Chernoff vs Chebyshev for Rademacher sums
a = .2; ns = np.arange(5, 301, 5); ex = []
for m in ns: ex.append(binom.sf(np.floor(m*(1+a)/2+1e-9), m, .5))
Ia = 1-h2((1+a)/2)
fig, ax = plt.subplots(figsize=(5.2, 3.3))
ax.semilogy(ns, ex, 'k-', label='exact tail'); ax.semilogy(ns, np.minimum(1, 1/(ns*a**2)), 'b--', label=r'Chebyshev $\sigma^2/(na^2)$')
ax.semilogy(ns, np.exp(-ns*a**2/2), 'c-.', label=r'Hoeffding $e^{-na^2/2}$'); ax.semilogy(ns, 2.**(-ns*Ia), 'r-', label=r'Chernoff $2^{-nI(a)}$')
ax.set_xlabel(r'$n$'); ax.set_ylabel(r'$\Pr\{\frac{1}{n}\sum X_i>a\}$, $a=0.2$'); ax.set_ylim(1e-12, 2); ax.set_xlim(0, 300); ax.legend(fontsize=8)
save(fig, 'ch08_chernoff', params=dict(a=a))
# ---- (6) universal-code exponent
R = .8; qR = brentq(lambda q: h2(q)-R, 1e-9, .5); D = lambda a, q: a*np.log2(a/q)+(1-a)*np.log2((1-a)/(1-q))
q = np.linspace(1e-3, 1-1e-3, 999); E = np.where(q < qR, D(qR, q), np.where(q > 1-qR, D(1-qR, q), 0))
fig, ax = plt.subplots(figsize=(5.2, 3.2)); ax.plot(q, E, 'r-'); ax.set_xlim(0, 1); ax.set_ylim(0, 2.5)
ax.axvline(qR, color='k', ls=':'); ax.axvline(1-qR, color='k', ls=':'); ax.set_xlabel(r'true source parameter $Q(1)=q$'); ax.set_ylabel(r'error exponent $D(P^*\|Q)$ [bits]')
ax.text(.5, .1, r'$h_b(q)>R$: $P_e\not\to0$', ha='center', fontsize=8); ax.text(qR/2, 1.9, r'$P_e\to0$', ha='center', fontsize=8); ax.text(1-qR/2, 1.9, r'$P_e\to0$', ha='center', fontsize=8)
save(fig, 'ch08_univ', params=dict(R=R, qR=qR))
# ---- (7) tilted family
p1 = np.array([.2, .8]); p0 = np.array([.7, .3]); lam = np.linspace(0, 1, 201)
def Pl(l):
    w = p1**l*p0**(1-l); return w/w.sum()
d0 = [np.sum(Pl(l)*np.log2(Pl(l)/p0)) for l in lam]; d1 = [np.sum(Pl(l)*np.log2(Pl(l)/p1)) for l in lam]
fig, ax = plt.subplots(figsize=(5.2, 3.2)); ax.plot(lam, d0, 'r-', label=r'$D(P_\lambda\|P_0)$'); ax.plot(lam, d1, 'b--', label=r'$D(P_\lambda\|P_1)$')
ax.set_xlabel(r'$\lambda$'); ax.set_ylabel('relative entropy [bits]'); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.legend()
save(fig, 'ch08_tilt', params=dict(P1=p1.tolist(), P0=p0.tolist()))
# ---- (8) central binomial
k = np.arange(1, 61); c = np.exp(gammaln(2*k+1)-2*gammaln(k+1)-2*k*np.log(2))
fig, ax = plt.subplots(figsize=(5.2, 3.2)); ax.loglog(k, c, 'ko', ms=3, label=r'$\binom{2k}{k}/4^k$'); kk = np.linspace(1, 60, 200)
ax.loglog(kk, 1/np.sqrt(np.pi*kk), 'r-', label=r'$1/\sqrt{\pi k}$'); ax.loglog(kk, 1/(2*kk+1), 'b--', label=r'lower bound $1/(2k+1)$'); ax.loglog(kk, 1/np.sqrt(2*kk+1), 'c-.', label=r'upper bound $1/\sqrt{2k+1}$')
ax.set_xlabel(r'$k$'); ax.set_ylabel(r'$\Pr\{\text{exactly }k\text{ heads in }2k\text{ tosses}\}$'); ax.set_xlim(1, 60); ax.legend(fontsize=8)
save(fig, 'ch08_central', params=dict(kmax=60))
