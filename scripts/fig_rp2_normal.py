"""Running fraction of 1s in binary digits: random omega, sqrt(2)-1, 1/3, 1/2; and the Borel normal-number numbers."""
import sys, os, math, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, matplotlib.pyplot as plt
N = 10**5
rng = np.random.default_rng(3)
def digits_rational(p, q, n):
    out = []; r = p
    for _ in range(n):
        r *= 2; out.append(1 if r >= q else 0); r %= q
    return np.array(out)
s2 = math.isqrt(2 << (2 * N)) - (1 << N)          # binary digits of sqrt2 - 1 (N digits)
d_s2 = np.array([int(c) for c in bin(s2)[2:].zfill(N)])
d_rand = rng.integers(0, 2, N)
d_third = digits_rational(1, 3, N)
d_half = digits_rational(1, 2, N)
d_zero = np.zeros(N, int); d_zero[:] = 0
n = np.arange(1, N + 1)
fr = lambda d: np.cumsum(d) / n
# fraction for a non-normal real: digits 1 only at positions 2^k  (frequency 0 although irrational)
d_sp = np.zeros(N, int); d_sp[[2**k - 1 for k in range(int(math.log2(N)) + 1) if 2**k <= N]] = 1
fig, ax = plt.subplots()
for d, lab, ls, c in [(d_rand, r'random $\omega$', '-', 'k'), (d_s2, r'$\sqrt{2}-1$', '--', 'r'), (d_third, r'$1/3=0.0101\ldots$', '-.', 'b'),
                      (d_half, r'$1/2=0.1000\ldots$', ':', 'g'), (d_sp, r'ones only at $n=2^k$', (0, (5, 1, 1, 1, 1, 1)), 'm')]:
    ax.semilogx(n, fr(d), ls=ls, color=c, label=lab)
ax.semilogx(n, 0.5 + 1 / (2 * np.sqrt(n)), 'c-', lw=0.8, label=r'$\frac{1}{2}\pm\frac{1}{2\sqrt{n}}$'); ax.semilogx(n, 0.5 - 1 / (2 * np.sqrt(n)), 'c-', lw=0.8)
ax.set_xlabel(r'number of binary digits $n$'); ax.set_ylabel(r'fraction of digits equal to 1, $S_n/n$'); ax.set_ylim(-0.02, 1.02)
ax.legend(loc='upper right', fontsize=8)
print({k: float(fr(d)[-1]) for k, d in [('rand', d_rand), ('sqrt2', d_s2), ('third', d_third), ('half', d_half), ('sp', d_sp)]})
print('max |S_n/n-1/2|*sqrt(n) sqrt2 over n>=100:', float(np.max(np.abs(fr(d_s2)[99:] - .5) * np.sqrt(n[99:]))))
fs.save(fig, 'ch20_rp_normal', params=dict(N=N, seed=3))
