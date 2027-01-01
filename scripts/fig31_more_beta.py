"""ch31 more: (1) estimating a mixture-fraction PDF from a noisy time series and fitting a beta PDF."""
from figstyle import *
from scipy.stats import beta as B
from scipy.special import gammaln
rng = np.random.default_rng(5)
Zm, g = 0.3, 0.2; a = Zm*(1/g-1); b = (1-Zm)*(1/g-1); sn = 0.10; N = 20000
# correlated samples: Gaussian copula with exponential autocorrelation, integral time 5 samples
rho = np.exp(-1/5.); x = np.zeros(N); x[0] = rng.standard_normal()
for i in range(1, N): x[i] = rho*x[i-1]+np.sqrt(1-rho**2)*rng.standard_normal()
from scipy.stats import norm
Z = B.ppf(norm.cdf(x), a, b); Zn = Z+sn*rng.standard_normal(N)
def fitmom(m, v): 
    gg = v/(m*(1-m)); return m*(1/gg-1), (1-m)*(1/gg-1), gg
m1, v1 = Zn.mean(), Zn.var(); a1, b1, g1 = fitmom(m1, v1)
m2, v2 = m1, v1-sn**2; a2, b2, g2 = fitmom(m2, v2)
print('true a,b,g', a, b, g, 'sample mean/var clean', Z.mean(), Z.var(), 'noisy', m1, v1)
print('naive a,b,g', a1, b1, g1, 'corrected', a2, b2, g2, 'frac outside [0,1]', np.mean((Zn < 0) | (Zn > 1)))
Teff = N/(2*5); print('Neff', Teff, 'rel. std of mean', Z.std()/np.sqrt(Teff), 'rel err var', np.sqrt(2/Teff))
zz = np.linspace(0.002, 0.998, 500)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
ax[0].plot(np.arange(300)*1.0, Zn[:300], 'k-', lw=0.8); ax[0].plot(np.arange(300), Z[:300], 'r--', lw=0.8); ax[0].set_xlabel('sample index'); ax[0].set_ylabel(r'$Z$ (red: true, black: measured)')
ax[1].hist(Zn, bins=np.linspace(-0.35, 1.35, 52), density=True, color='0.85', edgecolor='0.5', label='histogram, noisy data')
ax[1].plot(zz, B.pdf(zz, a, b), 'k-', label=r'true beta, $g=%.2f$' % g)
ax[1].plot(zz, B.pdf(zz, a1, b1), 'r--', label=r'naive moments, $g=%.2f$' % g1); ax[1].plot(zz, B.pdf(zz, a2, b2), 'b-.', label=r'noise-corrected, $g=%.2f$' % g2)
ax[1].set_ylim(0, 3.5); ax[1].set_xlabel(r'$Z$'); ax[1].set_ylabel(r'$P(Z)$'); ax[1].legend(fontsize=8)
fig.tight_layout(); save(fig, 'ch31_more_beta', params=dict(Zm=Zm, g=g, noise=sn, N=N, seed=5, T_I=5))
