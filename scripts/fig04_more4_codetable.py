import numpy as np, figstyle as fs
from scipy.stats import binom
from scipy.special import gammaln
plt = fs.plt
def hb(p): return -p*np.log2(p)-(1-p)*np.log2(1-p)
d = 0.05; C = 1 - hb(d); ln2 = np.log(2)
def blk(n, t): return binom.sf(t, n, d)
def spb(n, k):
    """Sphere-packing converse: P_err >= 1 - (probability of the 2^(n-k) most likely noise patterns), valid for every code."""
    lns = (n-k)*ln2; i = np.arange(n+1)
    lnC = gammaln(n+1)-gammaln(i+1)-gammaln(n-i+1); cum = np.logaddexp.accumulate(lnC)
    j = np.searchsorted(cum, lns)
    if j > n: return 0.0
    pc = binom.cdf(j-1, n, d) if j > 0 else 0.0
    prev = np.exp(cum[j-1]-lnC[j]) if j > 0 else 0.0
    frac = max(0.0, min(1.0, np.exp(lns-lnC[j]) - prev))
    return max(1.0 - pc - frac*binom.pmf(j, n, d), 1e-300)
codes = [('uncoded', 1, 1, 0), ('rep 3', 3, 1, 1), ('rep 5', 5, 1, 2), ('rep 7', 7, 1, 3), ('rep 11', 11, 1, 5), ('Hamming (7,4)', 7, 4, 1), ('Hamming (15,11)', 15, 11, 1), ('Hamming (31,26)', 31, 26, 1), ('Golay (23,12)', 23, 12, 3)]
print('C', C)
res = []
for name, n, k, t in codes:
    e = blk(n, t); res.append((name, n, k, k/n, e)); print(f'{name:18s} n={n:3d} k={k:3d} R={k/n:.4f} Pblock={e:.3e} bound={spb(n,k):.3e}')
fig, ax = plt.subplots()
for n, ls, c in [(23, '-', 'k'), (127, '--', 'r'), (1000, '-.', 'b')]:
    ks = np.arange(1, n); R = ks/n; ax.semilogy(R, [spb(n, k) for k in ks], ls=ls, color=c, label=f'bound, $n={n}$')
mk = {'rep': ('s', 'c', 'repetition'), 'Ham': ('^', 'm', 'Hamming'), 'Gol': ('o', 'g', 'Golay'), 'unc': ('D', 'k', 'uncoded')}; seen = set()
for name, n, k, r, e in res:
    m, c, lab = mk[name[:3]]; ax.semilogy([r], [e], m, color=c, ls='none', ms=6, label=None if name[:3] in seen else lab); seen.add(name[:3])
ax.axvline(C, color='k', ls=':'); ax.set_ylim(1e-12, 1.5); ax.set_xlim(0, 1.02)
ax.set_xlabel('code rate $R=k/n$ (bit per channel use)'); ax.set_ylabel('block error probability')
ax.legend(loc='lower right', fontsize=8); fs.save(fig, 'ch04_more4_codetable', params=dict(delta=d))
for n, k in [(23, 12), (127, 64), (1000, 500), (1000, 700)]: print(n, k, f'{spb(n,k):.3e}')
