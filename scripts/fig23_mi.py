"""Mutual information versus correlation: nonlinear dependence y = x^2 + noise."""
from fig23_common import *
rng = np.random.default_rng(1)
def mi_hist(x, y, B=30):
    h, _, _ = np.histogram2d(x, y, B); p = h/h.sum(); px = p.sum(1, keepdims=True); py = p.sum(0, keepdims=True); m = p > 0
    return (p[m]*np.log2(p[m]/(px@py)[m])).sum()
N = 200000; x = rng.normal(size=N)
fig, ax = plt.subplots(1, 3, figsize=(7.6, 2.7))
y = x**2 + 0.2*rng.normal(size=N); ax[0].plot(x[:3000], y[:3000], 'k.', ms=1.5, rasterized=True); ax[0].set_xlabel('$x$'); ax[0].set_ylabel('$y=x^2+0.2\\,\\xi$')
print('corr', np.corrcoef(x, y)[0, 1], 'MI', mi_hist(x, y))
sn = np.logspace(-2, 1, 14); M1 = []; C1 = []; M2 = []
for s in sn:
    y = x**2 + s*rng.normal(size=N); M1.append(mi_hist(x, y)); C1.append(abs(np.corrcoef(x, y)[0, 1]))
    y = x + s*rng.normal(size=N); M2.append(mi_hist(x, y))
ax[1].semilogx(sn, M1, 'k-o', ms=3, label=r'$y=x^2+\sigma_n\xi$'); ax[1].semilogx(sn, M2, 'r--s', ms=3, label=r'$y=x+\sigma_n\xi$')
ax[1].set_xlabel(r'noise level $\sigma_n$'); ax[1].set_ylabel('$I(X;Y)$ (bit)'); ax[1].legend(fontsize=7)
ax[2].semilogx(sn, C1, 'k-o', ms=3, label=r'$|\rho|$, parabola'); rho_ = 1/np.sqrt(1+sn**2); ax[2].semilogx(sn, rho_, 'r--s', ms=3, label=r'$|\rho|$, linear'); ax[2].set_xlabel(r'noise level $\sigma_n$'); ax[2].set_ylabel(r'$|\rho|$'); ax[2].legend(fontsize=7)
print('MI(linear) theory', -0.5*np.log2(1-rho_**2)[[0, 7, 13]], 'est', np.array(M2)[[0, 7, 13]], 'parab corr', C1[:3])
fs.save(fig, 'ch23_mi', params=dict(N=N, B=30))
