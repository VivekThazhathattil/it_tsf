"""LEC-p1: scale-dependent PDFs of increments of a cascade-volatility 'price' process (finance-like) vs a Gaussian random walk."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
rng = np.random.default_rng(11)
J, lam, R = 16, 0.35, 48; T = 2 ** J
lags = 2 ** np.arange(0, 11)
inc = {t: [] for t in lags}; kur = np.zeros(len(lags)); kur_g = np.zeros(len(lags)); skew = np.zeros(len(lags))
for r in range(R):
    w = np.ones(1)
    for j in range(J): w = np.repeat(w, 2) * np.exp(lam * rng.normal(size=2 ** (j + 1)) - lam ** 2 / 2)   # mean-1 lognormal weights
    sig = np.sqrt(w)                       # volatility; <sigma^2>=1
    x = np.cumsum(sig * rng.normal(size=T)); xg = np.cumsum(rng.normal(size=T))
    for i, t in enumerate(lags):
        d = x[t:] - x[:-t]; dg = xg[t:] - xg[:-t]
        kur[i] += np.mean(d ** 4) / np.mean(d ** 2) ** 2 / R; kur_g[i] += np.mean(dg ** 4) / np.mean(dg ** 2) ** 2 / R; skew[i] += np.mean(d ** 3) / np.mean(d ** 2) ** 1.5 / R
        if r < 12 and t in (1, 16, 256): inc[t].append(d / np.sqrt(np.mean(d ** 2)))
for t, k, kg, s in zip(lags, kur, kur_g, skew): print('lag %5d flatness cascade %.3f gaussian walk %.3f skewness %.3f' % (t, k, kg, s))
print('analytic lag-1 flatness 3*exp(...) : 3*<w^2>/<w>^2 with <w^2>=exp(lam^2 J) = %.3f' % (3 * np.exp(lam ** 2 * J)))
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.2))
for t, c, m in ((1, 'k', 'o'), (16, 'r', 's'), (256, 'b', '^')):
    d = np.concatenate(inc[t]); h, e = np.histogram(d, bins=70, range=(-10, 10), density=True); xc = (e[1:] + e[:-1]) / 2
    ax[0].semilogy(xc[h > 0], h[h > 0], m, color=c, ms=3, mfc='none', label=r'$\tau=%d$' % t)
g = np.linspace(-10, 10, 400); ax[0].semilogy(g, np.exp(-g ** 2 / 2) / np.sqrt(2 * np.pi), 'g-', lw=1, label='Gaussian'); ax[0].set_ylim(1e-7, 1)
ax[0].set_xlabel(r'standardised increment $\Delta_\tau x/\mathrm{rms}$'); ax[0].set_ylabel('PDF'); ax[0].legend(loc='lower center', fontsize=8)
ax[1].loglog(lags, kur, 'ko-', ms=4, label='cascade volatility'); ax[1].loglog(lags, kur_g, 'r--s', ms=4, label='Gaussian random walk')
ax[1].set_xlabel(r'lag $\tau$ (time steps)'); ax[1].set_ylabel('flatness of increments'); ax[1].legend(loc='upper right')
for a, tt in zip(ax, 'ab'): a.text(0.02, 0.92, '(%s)' % tt, transform=a.transAxes)
fig.tight_layout(); fs.save(fig, 'ch29_lec_finance', params=dict(J=J, lam=lam, R=R))
