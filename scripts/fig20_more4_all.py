import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
from figstyle import plt, LS
from scipy.special import gammaln, gammaln as gl
from scipy.stats import poisson, binom
h2 = lambda p: np.where((p > 0) & (p < 1), -p*np.log2(np.clip(p, 1e-300, 1)) - (1-p)*np.log2(np.clip(1-p, 1e-300, 1)), 0.)
# ---- Q1: common cause vs collider
q = np.linspace(0, .5, 201)
Icc = 1 - h2(2*q*(1-q)); Icoll = 1 - h2(q)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].plot(q, Icc, 'k-', label=r'$I(X;Y)$'); ax[0].plot(q, 0*q, 'r--', label=r'$I(X;Y|Z)$')
ax[0].set_xlabel('flip probability $q$'); ax[0].set_ylabel('mutual information (bit)'); ax[0].legend(loc='upper right'); ax[0].text(.25, .6, 'common cause', fontsize=9)
ax[1].plot(q, 0*q, 'k-', label=r'$I(X;Y)$'); ax[1].plot(q, Icoll, 'r--', label=r'$I(X;Y|Z)$')
ax[1].set_xlabel('flip probability $q$'); ax[1].set_ylabel('mutual information (bit)'); ax[1].legend(loc='upper right'); ax[1].text(.25, .6, 'collider (XOR)', fontsize=9)
fig.tight_layout(); fs.save(fig, 'ch20_more4_condindep', params=dict(q='0..0.5'))
for qq in (0.1, 0.2): print('q', qq, 'Icc', 1-h2(2*qq*(1-qq)), 'Icoll', 1-h2(qq))
# ---- Q2: Stirling
def lc(n, k): return (gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1))/np.log(2)
n = np.arange(10, 1001)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
for p, c, l in ((0.5, 'k', '$p=0.5$'), (0.1, 'r', '$p=0.1$')):
    k = np.round(n*p); pp = k/n
    d = lc(n, k)-n*h2(pp); corr = -0.5*np.log2(2*np.pi*n*pp*(1-pp))
    ax[0].plot(n, d, c+'-', label=l+' exact'); ax[0].plot(n, corr, c+'--', label=l+' formula')
    ax[1].semilogy(n, np.abs(lc(n, k)-n*h2(pp)-corr), c+'-', label=l)
ax[0].set_xscale('log'); ax[0].set_xlabel('$n$'); ax[0].set_ylabel(r'$\log_2\binom{n}{k}-nh(k/n)$ (bit)'); ax[0].legend()
ax[1].set_xscale('log'); ax[1].set_xlabel('$n$'); ax[1].set_ylabel('error of the formula (bit)'); ax[1].legend()
fig.tight_layout(); fs.save(fig, 'ch20_more4_stirling')
for nn, kk in ((100, 10), (100, 50), (20, 2)):
    p = kk/nn; print('n,k', nn, kk, 'log2C', lc(nn, kk), 'nh', nn*h2(p), 'corr', -0.5*np.log2(2*np.pi*nn*p*(1-p)))
# ---- Q3: entropy rate of two-state Markov chain
a, b = 0.1, 0.3; pi1 = a/(a+b); P = np.array([[1-a, a], [b, 1-b]]); pi = np.array([1-pi1, pi1])
rate = pi[0]*h2(a)+pi[1]*h2(b); H1 = h2(pi1); print('rate', rate, 'H1', H1, 'pi', pi)
Hn = []; Cn = []
for m in range(1, 15):
    ps = np.array([1.])
    # joint pmf over sequences of length m
    j = pi.copy()
    for _ in range(m-1): j = (j[:, None]*P[np.arange(len(j)) % 2]).reshape(-1)
    Hn.append(-(j*np.log2(j)).sum())
Hn = np.array(Hn); ms = np.arange(1, 15)
cond = np.r_[Hn[0], np.diff(Hn)]
print('Hn/n', Hn/ms); print('cond', cond)
fig, ax = plt.subplots(figsize=(5.2, 3.3))
ax.plot(ms, Hn/ms, 'ko-', label=r'$H(X_1,\dots,X_m)/m$'); ax.plot(ms, cond, 'rs--', label=r'$H(X_m|X_1,\dots,X_{m-1})$')
ax.axhline(rate, color='b', ls=':', label='entropy rate'); ax.axhline(H1, color='g', ls='-.', label='i.i.d. value $H(X_1)$')
ax.set_xlabel('block length $m$'); ax.set_ylabel('bit per symbol'); ax.legend(); fig.tight_layout(); fs.save(fig, 'ch20_more4_entrate', params=dict(a=a, b=b))
# ---- Q4: count maxent
def Hpmf(p): p = p[p > 0]; return -(p*np.log2(p)).sum()
ms_ = np.linspace(0.1, 10, 100); K = np.arange(0, 400)
Hg = (ms_+1)*np.log2(ms_+1)-ms_*np.log2(ms_)
Hp = np.array([Hpmf(poisson.pmf(K, m)) for m in ms_])
Hb = np.array([Hpmf(binom.pmf(np.arange(0, 21), 20, m/20)) for m in ms_])
fig, ax = plt.subplots(figsize=(5.2, 3.3))
ax.plot(ms_, Hg, 'k-', label='geometric'); ax.plot(ms_, Hp, 'r--', label='Poisson'); ax.plot(ms_, Hb, 'b-.', label='binomial, $N=20$')
ax.set_xlabel('mean count $m$'); ax.set_ylabel('entropy (bit)'); ax.legend(); fig.tight_layout(); fs.save(fig, 'ch20_more4_counts')
for m in (1, 2, 5):
    print('m', m, 'geo', (m+1)*np.log2(m+1)-m*np.log2(m), 'poi', Hpmf(poisson.pmf(K, m)), 'bin', Hpmf(binom.pmf(np.arange(0, 2*m+1), 2*m, .5)))
