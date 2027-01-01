from figstyle import *
from scipy.stats import binom
th0, th1, n = .3, .6, 30
l1, l0 = np.log2(th1/th0), np.log2((1-th1)/(1-th0))
k = np.arange(n+1); S = k*l1+(n-k)*l0
p0, p1 = binom.pmf(k, n, th0), binom.pmf(k, n, th1)
al, be = p0[S >= 0].sum(), p1[S < 0].sum(); print(al, be, k[S >= 0].min())
fig, ax = plt.subplots(figsize=(5.2, 3.1))
ax.bar(S-.12, p0, .24, color='none', edgecolor='k', label=r'$H_0$: Bern(0.3)')
ax.bar(S+.12, p1, .24, color='none', edgecolor='r', hatch='//', label=r'$H_1$: Bern(0.6)')
ax.bar((S-.12)[S >= 0], p0[S >= 0], .24, color='k'); ax.bar((S+.12)[S < 0], p1[S < 0], .24, color='r')
ax.axvline(0, color='b', ls='--'); ax.set_xlabel(r'$S_{30}=\sum_i\log_2\frac{P_1(X_i)}{P_0(X_i)}$ (bits)'); ax.set_ylabel('probability'); ax.legend(loc='upper left')
fig.tight_layout(); save(fig, 'ch03_lrt_hist', params=dict(n=n, alpha=al, beta=be))
