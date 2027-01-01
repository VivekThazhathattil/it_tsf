"""Log-normal PDF with mode, median, mean; Gaussian check of ln X (ch20)."""
import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
from scipy import stats
fig, (a, b) = plt.subplots(1, 2, figsize=(8.6, 3.3))
x = np.linspace(1e-3, 6, 2000)
for s, ls, c in [(0.5, '-', 'k'), (1.0, '--', 'r')]:
    a.plot(x, stats.lognorm.pdf(x, s), ls, color=c, label=f'$\\sigma={s}$')
s = 1.0
for v, lab, ls, c in [(np.exp(-s*s), 'mode', ':', 'b'), (1.0, 'median', '-.', 'c'), (np.exp(s*s/2), 'mean', ':', 'm')]:
    a.axvline(v, ls=ls, color=c, lw=1.2, label=f'{lab} ($\\sigma=1$)')
a.set_xlim(0, 6); a.set_ylim(0, 1.3); a.set_xlabel('$x$'); a.set_ylabel('$f_X(x)$'); a.legend(loc='upper right')
rng = np.random.default_rng(5); X = rng.lognormal(0.0, 1.0, 200000)
Y = np.log(X); t = np.linspace(-4.5, 4.5, 400)
b.hist(Y, bins=70, density=True, color='0.8', edgecolor='none', label='samples of $\\ln X$')
b.plot(t, stats.norm.pdf(t), 'r--', label='$N(0,1)$')
b.set_xlabel('$\\ln X$'); b.set_ylabel('density'); b.legend(loc='upper right')
fs.save(fig, 'ch20_c2_lognormal', params=dict(seed=5, n=200000, mu=0))
