"""Audit figure for ch22 Q16: law of one die given that n dice average 4.5 (exact counting) versus the MaxEnt limit."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
from figstyle import plt, LS
from scipy import optimize
k = np.arange(1, 7)
lam = optimize.brentq(lambda l: (k * np.exp(-l * k)).sum() / np.exp(-l * k).sum() - 4.5, -2, 2)
pinf = np.exp(-lam * k); pinf /= pinf.sum()
base = np.zeros(7); base[1:] = 1
def cond(n):
    poly = np.array([1.])
    for _ in range(n - 1): poly = np.convolve(poly, base)
    tot = int(round(4.5 * n)); w = np.array([poly[tot - j] if 0 <= tot - j < len(poly) else 0. for j in k]); return w / w.sum()
ns = np.array([2, 4, 6, 10, 16, 20, 30, 50, 80, 120, 200])
tv = [0.5 * np.abs(cond(n) - pinf).sum() for n in ns]
fig, axs = plt.subplots(1, 2, figsize=(7.6, 3.2))
axs[0].plot(k, np.ones(6) / 6, color='0.5', ls=':', label='uniform die (mean 3.5)')
for n, c, ls in ((10, 'r', '--'), (50, 'b', '-.')): axs[0].plot(k, cond(n), c + 'o', ls=ls, ms=4, label=f'$n={n}$')
axs[0].plot(k, pinf, 'k-', label=r'$n\to\infty$: $p_k\propto e^{-\lambda k}$')
axs[0].set_xlabel('face $k$ of one die'); axs[0].set_ylabel('probability'); axs[0].legend(loc='upper left', fontsize=8)
axs[1].loglog(ns, tv, 'ks-', ms=3, label='exact')
axs[1].loglog(ns, tv[3] * ns[3] / ns, 'r--', label=r'$\propto1/n$')
axs[1].set_xlabel('number of dice $n$'); axs[1].set_ylabel('total-variation distance'); axs[1].legend(fontsize=8)
fs.save(fig, 'ch22_audit_gibbs', params=dict(lam=lam, ns=ns.tolist()))
print(lam, list(zip(ns, np.round(tv, 5))))
