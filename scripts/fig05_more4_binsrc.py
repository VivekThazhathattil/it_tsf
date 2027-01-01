import numpy as np, figstyle as fs
from scipy.stats import binom
from scipy.optimize import brentq
plt = fs.plt
def hb(p): p = np.clip(p, 1e-15, 1-1e-15); return -p*np.log2(p)-(1-p)*np.log2(1-p)
d = 0.11; C = 1 - hb(d)
def Dopt(k):
    v = 1 - k*C
    return 0.0 if v <= 0 else brentq(lambda D: hb(D) - v, 1e-15, 0.5)
def Drep(n):   # n-fold repetition, majority vote (ties: random guess)
    if n % 2: return binom.sf(n//2, n, d)
    return binom.sf(n//2, n, d) + 0.5*binom.pmf(n//2, n, d)
ks = np.linspace(0.2, 2.4, 400)
fig, ax = plt.subplots()
ax.semilogy(ks, [max(Dopt(k), 1e-6) for k in ks], 'k-', label=r'optimal $D^*(\kappa)$: $1-h_b(D)=\kappa C$')
ns = np.arange(1, 7); ax.semilogy(ns, [Drep(n) for n in ns], 'rs--', label='repetition code, majority vote')
ax.set_ylim(1e-4, 1); ax.set_xlim(0.2, 6.2); ax.set_xlabel(r'channel uses per source bit $\kappa$'); ax.set_ylabel('bit-error fraction $D$')
ax.legend(loc='lower left'); fs.save(fig, 'ch05_more4_binsrc', params=dict(delta=d))
print('C', C, 'D*(1)', Dopt(1), 'D*(1.5)', Dopt(1.5), 'D*(2)', Dopt(2), 'k_min', 1/C, 'D*(0.5)', Dopt(0.5))
for n in range(1, 12): print(n, Drep(n))
print('uncoded D with kappa=1', d, 'Dopt(1.8)', Dopt(1.8))
