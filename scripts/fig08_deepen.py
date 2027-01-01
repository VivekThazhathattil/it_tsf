"""Extra explanatory figures for chapter 08 (problem sets I)."""
from figstyle import *
from scipy.stats import binom, norm, poisson
import math
from math import comb
h2 = lambda p: -p*np.log2(p)-(1-p)*np.log2(1-p)
# ---- limsup / liminf envelopes
n = np.arange(1, 41); a = (-1.)**n*(1+1/n)
S = np.array([a[i:].max() for i in range(len(a))]); I = np.array([a[i:].min() for i in range(len(a))])
fig, ax = plt.subplots(figsize=(5.6, 2.8))
ax.plot(n, a, 'ko', ms=3, label=r'$a_n=(-1)^n(1+1/n)$'); ax.plot(n, S, 'r-', label=r'$S_n=\sup_{m\geq n}a_m$'); ax.plot(n, I, 'b--', label=r'$I_n=\inf_{m\geq n}a_m$')
ax.axhline(1, color='r', lw=.5, ls=':'); ax.axhline(-1, color='b', lw=.5, ls=':')
ax.set_xlabel(r'$n$'); ax.set_ylabel(r'$a_n$'); ax.set_xlim(0, 41); ax.set_ylim(-2.2, 2.7); ax.legend(loc='upper right', ncol=1, fontsize=8)
save(fig, 'ch08_limsup', params=dict(N=40))
# ---- Cesaro means
fig, ax = plt.subplots(1, 2, figsize=(6.6, 2.7)); m = np.arange(1, 101)
an = 1+np.cos(m)/np.sqrt(m)*3; bn = np.cumsum(an)/m
ax[0].plot(m, an, 'k.', ms=3, label=r'$a_n\to1$'); ax[0].plot(m, bn, 'r-', label=r'$b_n$ (running mean)'); ax[0].axhline(1, color='b', ls='--', lw=.7)
ax[0].set_xlabel(r'$n$'); ax[0].set_ylabel(r'value'); ax[0].legend(fontsize=7, loc='upper right')
a2 = (-1.)**m; b2 = np.cumsum(a2)/m
ax[1].plot(m, a2, 'k.', ms=3, label=r'$a_n=(-1)^n$'); ax[1].plot(m, b2, 'r-', label=r'$b_n=-1/n$ or $0$'); ax[1].set_xlabel(r'$n$'); ax[1].set_ylabel(r'value'); ax[1].legend(fontsize=7, loc='center right')
fig.tight_layout(); save(fig, 'ch08_cesaro', params=dict(N=100))
# ---- Fekete: no-two-adjacent-ones sequences
Fb = [1, 2]
for i in range(80): Fb.append(Fb[-1]+Fb[-2])
nn = np.arange(1, 41); s = np.array([np.log2(Fb[k]) for k in nn])
fig, ax = plt.subplots(figsize=(5.4, 2.8))
ax.plot(nn, s/nn, 'ko-', ms=3, label=r'$s_n/n$'); ax.axhline(np.log2((1+5**.5)/2), color='r', ls='--', label=r'$\log_2\frac{1+\sqrt{5}}{2}=0.694$')
ax.set_xlabel(r'block length $n$'); ax.set_ylabel(r'$s_n/n$ [bits per site]'); ax.set_ylim(0.6, 1.02); ax.set_xlim(0, 41); ax.legend(loc='upper right')
save(fig, 'ch08_fekete', params=dict(N=40))
# ---- binary entropy slope
p = np.linspace(1e-4, 1-1e-4, 800)
fig, ax = plt.subplots(1, 2, figsize=(6.6, 2.8))
ax[0].plot(p, h2(p), 'k-', label=r'$h(p)$'); ax[0].plot(p, p*np.log2(np.e/p), 'r--', label=r'$p\log_2(\mathrm{e}/p)$'); ax[0].set_xlim(0, 1); ax[0].set_ylim(0, 1.3)
ax[0].set_xlabel(r'$p$'); ax[0].set_ylabel(r'bits'); ax[0].legend(fontsize=7, loc='upper right')
ax[1].plot(p, np.log2((1-p)/p), 'k-'); ax[1].axhline(0, color='0.5', lw=.5); ax[1].set_ylim(-6, 6); ax[1].set_xlim(0, 1)
ax[1].set_xlabel(r'$p$'); ax[1].set_ylabel(r"$h'(p)=\log_2\frac{1-p}{p}$ [bits]")
fig.tight_layout(); save(fig, 'ch08_hslope')
# ---- Bin(100,0.005)
k = np.arange(0, 11); pm = binom.pmf(k, 100, .005)
fig, ax = plt.subplots(figsize=(5.4, 2.9))
ax.bar(k[:4], pm[:4], color='none', edgecolor='b', hatch='\\\\\\', label=r'blocks with codeword ($k\leq3$)'); ax.bar(k[4:], pm[4:], color='none', edgecolor='r', hatch='///', label=r'no codeword ($k\geq4$)')
ax.set_yscale('log'); ax.set_ylim(1e-9, 2); ax.set_xlabel(r'number of ones $k$ in the block'); ax.set_ylabel(r'$\Pr\{K=k\}$'); ax.legend(loc='upper right', fontsize=8)
save(fig, 'ch08_codebook', params=dict(n=100, p=.005))
# ---- minimum Q-weight: P=Ber(.7), Q=Ber(.5), n=100
nb = 100; kk = np.arange(0, nb+1)
fig, ax = plt.subplots(figsize=(5.6, 3.0))
ax.plot(kk, binom.pmf(kk, nb, .7), 'r-', label=r'$P^n$: $\mathrm{Ber}(0.7)$'); ax.plot(kk, binom.pmf(kk, nb, .5), 'b--', label=r'$Q^n$: $\mathrm{Ber}(0.5)$')
ax.axvspan(64, 100, color='0.85'); ax.text(76, 0.065, r'$C$: $k\geq64$' '\n' r'$P^n(C)=0.92$' '\n' r'$Q^n(C)=0.0033$', fontsize=8)
ax.set_xlabel(r'number of ones $k$'); ax.set_ylabel(r'$\Pr\{K=k\}$'); ax.set_xlim(30, 95); ax.legend(loc='upper left', fontsize=8)
save(fig, 'ch08_minQ', params=dict(n=nb))
# ---- number of types vs sequences
fig, ax = plt.subplots(figsize=(5.4, 2.9)); nr = np.arange(1, 101)
for A, c, ls in [(2, 'r', '-'), (3, 'b', '--'), (4, 'g', '-.')]:
    ax.semilogy(nr, [comb(x+A-1, A-1) for x in nr], c, ls=ls, label=r'types, $|\mathcal{A}|=%d$' % A)
ax.semilogy(nr, 4.**nr, 'k:', label=r'all sequences, $|\mathcal{A}|=4$'); ax.set_ylim(1, 1e30)
ax.set_xlabel(r'block length $n$'); ax.set_ylabel(r'count'); ax.legend(fontsize=8, loc='lower right'); ax.set_xlim(0, 100)
save(fig, 'ch08_ntypes')
# ---- Stirling for type class
fig, ax = plt.subplots(figsize=(5.4, 2.9)); tau = .3; nr = np.arange(5, 201)
ex = np.array([math.log2(comb(int(x), int(round(tau*x)))) for x in nr if abs(tau*x-round(tau*x)) < 1e-9]); nx = np.array([x for x in nr if abs(tau*x-round(tau*x)) < 1e-9])
ax.plot(nx, nx*h2(tau)-ex, 'ko', ms=3, label=r'exact deficit $nH-\log_2|T|$')
ax.plot(nr, .5*np.log2(2*np.pi*nr)+.5*np.log2(tau*(1-tau)), 'r-', label=r'Stirling: $\frac{1}{2}\log_2(2\pi n\tau(1-\tau))$')
ax.set_xlabel(r'$n$'); ax.set_ylabel(r'deficit [bits]'); ax.legend(fontsize=8, loc='upper left'); ax.set_xlim(0, 200)
save(fig, 'ch08_stirling', params=dict(tau=tau))
# ---- asymmetry of KL (Bernoulli)
q = np.linspace(1e-3, 1-1e-3, 600); kl = lambda a, b: a*np.log2(a/b)+(1-a)*np.log2((1-a)/(1-b))
fig, ax = plt.subplots(figsize=(5.4, 2.9))
ax.plot(q, kl(.5, q), 'r-', label=r'$D(\mathrm{Ber}(1/2)\,\|\,\mathrm{Ber}(q))$'); ax.plot(q, kl(q, .5), 'b--', label=r'$D(\mathrm{Ber}(q)\,\|\,\mathrm{Ber}(1/2))$')
ax.set_ylim(0, 3); ax.set_xlim(0, 1); ax.set_xlabel(r'$q$'); ax.set_ylabel(r'divergence [bits]'); ax.legend(fontsize=8, loc='upper center')
save(fig, 'ch08_klasym')
# ---- Neyman-Pearson regions
x = np.linspace(-4, 5, 600); fig, ax = plt.subplots(figsize=(5.6, 2.9)); mu1 = 1.
ax.plot(x, norm.pdf(x, 0), 'b-', label=r'$P^{(0)}$'); ax.plot(x, norm.pdf(x, mu1), 'r--', label=r'$P^{(1)}$')
xs = x > .5; ax.fill_between(x[xs], 0, norm.pdf(x[xs], 0), color='0.8')
c0 = (x > -2.4) & (x < -1.0); ax.fill_between(x[c0], 0, norm.pdf(x[c0], 0), hatch='///', facecolor='none', edgecolor='b')
ax.text(1.5, .14, r'$D_1$', fontsize=9); ax.text(-2.1, .03, r'$C_1$', fontsize=9)
ax.set_xlabel(r'$x$'); ax.set_ylabel(r'density'); ax.legend(fontsize=8, loc='upper left')
print('mass C1 under P0', norm.cdf(-1)-norm.cdf(-2.4), 'D1 under P0', norm.sf(.5), 'P1(D1)', norm.sf(.5-mu1), 'P1(C1)', norm.cdf(-1-mu1)-norm.cdf(-2.4-mu1))
save(fig, 'ch08_np', params=dict(mu1=mu1))
# ---- Poisson pair
kp = np.arange(0, 10); fig, ax = plt.subplots(figsize=(5.2, 2.8))
ax.bar(kp-.2, poisson.pmf(kp, 2), width=.4, color='none', edgecolor='r', hatch='///', label=r'$P_X$: $\lambda=2$'); ax.bar(kp+.2, poisson.pmf(kp, 1), width=.4, color='none', edgecolor='b', hatch='\\\\\\', label=r'$P_Y$: $\mu=1$')
ax.set_xlabel(r'$k$'); ax.set_ylabel(r'probability'); ax.legend(fontsize=8)
save(fig, 'ch08_poisson')
# ---- doubly stochastic mixing
Pm = np.array([[.5, .25, .25], [.25, .5, .25], [.25, .25, .5]]); al = np.array([1, 0, 0.]); Hs = []; comp = []
for i in range(9):
    comp.append(al.copy()); Hs.append(-(al[al > 0]*np.log2(al[al > 0])).sum()); al = al@Pm
comp = np.array(comp)
fig, ax = plt.subplots(1, 2, figsize=(6.6, 2.8)); t = np.arange(9)
for j, (c, ls) in enumerate(zip('rbg', ['-', '--', '-.'])): ax[0].plot(t, comp[:, j], c, marker='o', ms=3, ls=ls, label=r'state %d' % j)
ax[0].set_xlabel(r'step'); ax[0].set_ylabel(r'$a_j$'); ax[0].legend(fontsize=7)
ax[1].plot(t, Hs, 'ko-', ms=3); ax[1].axhline(np.log2(3), color='r', ls='--'); ax[1].set_xlabel(r'step'); ax[1].set_ylabel(r'$H(a)$ [bits]'); ax[1].text(3.5, np.log2(3)-.12, r'$\log_23$', color='r')
fig.tight_layout(); save(fig, 'ch08_mixing')
# ---- mismatch cost
q = np.linspace(.02, .98, 400); fig, ax = plt.subplots(figsize=(5.4, 2.9))
ax.plot(q, .5*np.log2(1/q)+.5*np.log2(1/(1-q)), 'r-', label=r'mean length $H+D$ (true $P=(1/2,1/2)$)'); ax.axhline(1, color='k', ls='--', label=r'$H(P)=1$')
ax.set_ylim(0.9, 3); ax.set_xlabel(r'$Q(1)$ assumed in the code design'); ax.set_ylabel(r'bits per letter'); ax.legend(fontsize=8, loc='upper center')
save(fig, 'ch08_mismatch')
# ---- Gaussian KL numeric check set aside; expurgation
rng = np.random.default_rng(3); M = 200; lam = np.sort(rng.exponential(.01, M)); eps = lam.mean()
fig, ax = plt.subplots(figsize=(5.4, 2.9)); ax.plot(np.arange(M)/M, lam, 'k-'); ax.axhline(eps, color='b', ls='--', label=r'average $\epsilon$'); ax.axhline(2*eps, color='r', ls=':', label=r'$2\epsilon$')
ax.axvline(.5, color='0.5', lw=.5); ax.set_xlabel(r'fraction of messages (sorted by $\lambda_w$)'); ax.set_ylabel(r'error probability $\lambda_w$'); ax.legend(fontsize=8, loc='upper left')
print('frac above 2eps', (lam > 2*eps).mean())
save(fig, 'ch08_expurg', params=dict(M=M))
