import numpy as np, figstyle as fs
from scipy import stats
plt = fs.plt
e = 0.1; C = 1-e; V = e*(1-e); eta = 1e-3; Qi = stats.norm.isf(eta)
n = np.logspace(np.log10(50), 4, 200); R = C-np.sqrt(V/n)*Qi
ns = np.array([100, 1000, 10000]); Rm = []
for m in ns:
    kk = max(k for k in range(m) if stats.binom.cdf(k-1, m, 1-e) <= eta); Rm.append(kk/m)
fig, ax = plt.subplots()
ax.semilogx(n, R, 'b-', label='normal approximation $C-\\sqrt{V/n}\\,Q^{-1}(\\eta)$')
ax.semilogx(ns, Rm, 'ro', label='exact MDS code')
ax.axhline(C, color='k', ls='--', label='capacity $C=0.9$')
ax.set_xlabel('blocklength $n$'); ax.set_ylabel('best rate $R^*$ (bit per use)')
ax.set_xticks([50, 100, 1000, 10000]); ax.set_xticklabels(['50', '$10^2$', '$10^3$', '$10^4$']); ax.minorticks_off(); ax.set_xlim(50, 10**4); ax.set_yticks([0.6, 0.8, 0.9]); ax.legend(fontsize=8, loc='lower right')
fs.save(fig, 'ch05_bec_blocklength', params=dict(eps=e, eta=eta))
