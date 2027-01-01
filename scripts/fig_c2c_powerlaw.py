"""CCDF of power law vs exponential and Gaussian tails with equal mean (ch20)."""
import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
from scipy import special
fig, ax = plt.subplots()
al, xm = 2.5, 1.0
mean = (al-1)/(al-2)*xm
x = np.logspace(0, 2.5, 300)
ax.loglog(x, (x/xm)**(1-al), 'k-', label='power law')
ax.loglog(x, np.exp(-(x-xm)/(mean-xm)), 'r--', label='exponential')
sg = (mean-xm)*np.sqrt(np.pi/2)
ax.loglog(x, special.erfc((x-xm)/(sg*np.sqrt(2))), 'b-.', label='half-Gaussian')
rng = np.random.default_rng(7); N = 10**6
X = xm*rng.random(N)**(-1/(al-1)); Xs = np.sort(X)
xs = np.logspace(0, 2.2, 14); ccdf = 1-np.searchsorted(Xs, xs)/N
ax.loglog(xs, ccdf, 'co', mfc='none', label='simulation')
ax.set_ylim(1e-12, 2); ax.set_xlim(1, 400)
ax.set_xlabel('$x/x_{\\min}$'); ax.set_ylabel('$\\Pr(X>x)$'); ax.legend(loc='lower left')
fs.save(fig, 'ch20_c2_powerlaw', params=dict(alpha=al, seed=7, N=N))
