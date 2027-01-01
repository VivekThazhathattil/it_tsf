from figstyle import *
from scipy.stats import binom
from scipy.special import gammaln
th = np.array([0.2, 0.7]); pi = np.array([0.5, 0.5])
ns = np.arange(1, 61)
I = []
for n in ns:
    k = np.arange(n+1); pk = np.array([binom.pmf(k, n, t) for t in th]); q = pi@pk
    with np.errstate(divide='ignore', invalid='ignore'): I.append(sum(pi[i]*np.nansum(np.where(pk[i] > 0, pk[i]*np.log2(pk[i]/q), 0)) for i in range(2)))
I = np.array(I)
fig, ax = plt.subplots(1, 2, figsize=(6.6, 2.9))
ax[0].plot(ns, I, 'r-', label=r'$I(X;Y^n)$'); ax[0].plot(ns, I/ns, 'k--', label=r'$\frac{1}{n}I(X;Y^n)$'); ax[0].axhline(1, color='0.5', ls=':', lw=0.8)
ax[0].text(30, 1.04, r'$H(X)=1$ bit', fontsize=8); ax[0].set_xlabel(r'block length $n$'); ax[0].set_ylabel('bits'); ax[0].set_xlim(0, 60); ax[0].set_ylim(0, 1.2); ax[0].legend(fontsize=8, loc='center right')
ax[0].set_xticks([0, 20, 40, 60]); ax[0].set_yticks([0, 0.4, 0.8, 1.2]); ax[0].set_yticklabels(['0.0', '0.4', '0.8', '1.2'])
nn = np.unique(np.logspace(0, 3.3, 60).astype(int))
def red(t, n):
    k = np.arange(n+1); lp = binom.logpmf(k, n, t)
    lq = gammaln(k+1)+gammaln(n-k+1)-gammaln(n+2)   # Laplace (uniform-prior) mixture, per sequence with k ones
    lP = k*np.log(t)+(n-k)*np.log(1-t)
    return np.sum(np.exp(lp)*(lP-lq))/np.log(2)
for t, c, l in [(0.5, 'r', '-'), (0.1, 'b', '--'), (0.02, 'k', '-.')]: ax[1].semilogx(nn, [red(t, n) for n in nn], color=c, ls=l, label=r'$D(P_{\theta}^n\|Q^n)$, $\theta=%g$' % t)
ax[1].semilogx(nn, 0.5*np.log2(nn/(2*np.pi*np.e))+0.5*np.log2(4), 'c:', lw=1.4, label=r'$\frac{1}{2}\log_2\frac{n}{2\pi e}+\frac{1}{2}\log_2\frac{1}{\theta(1-\theta)}$, $\theta=\frac{1}{2}$')
ax[1].set_xlabel(r'block length $n$'); ax[1].set_ylabel('redundancy (bits)'); ax[1].set_xlim(1, 2000); ax[1].set_ylim(0, 8); ax[1].set_yticks([0, 2, 4, 6, 8]); ax[1].set_xticks([1, 10, 100, 1000]); ax[1].set_xticklabels(['1', '10', '100', '1000'])
ax[1].legend(fontsize=7, loc='upper left')
fig.tight_layout(); save(fig, 'ch03_redundancy', params=dict(theta=th.tolist(), prior=pi.tolist()))
print(I[[0,4,9,19,59]], [red(0.5, n) for n in (10, 100, 1000)], 0.5*np.log2(1000))
