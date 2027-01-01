"""Fig: Runge interpolation (equispaced vs Chebyshev nodes) and train/test error vs polynomial degree."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
f = lambda x: 1/(1+25*x**2); xt = np.linspace(-1, 1, 1001); deg = 12
xe = np.linspace(-1, 1, deg+1); xc = np.cos(np.pi*(np.arange(deg+1)+.5)/(deg+1))
pe = np.polyfit(xe, f(xe), deg); cc = np.polynomial.chebyshev.chebfit(xc, f(xc), deg)
rng = np.random.default_rng(0); xtr = rng.uniform(-1, 1, 30); ytr = np.sin(3*xtr)+0.2*rng.normal(size=30)
xte = rng.uniform(-1, 1, 2000); yte = np.sin(3*xte)+0.2*rng.normal(size=2000); ds = np.arange(1, 13); tr = []; te = []
for d in ds:
    c = np.polynomial.chebyshev.chebfit(xtr, ytr, d); tr.append(np.mean((np.polynomial.chebyshev.chebval(xtr, c)-ytr)**2)); te.append(np.mean((np.polynomial.chebyshev.chebval(xte, c)-yte)**2))
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.2))
ax[0].plot(xt, f(xt), 'k-', label='$f(x)=1/(1+25x^2)$'); ax[0].plot(xt, np.polyval(pe, xt), 'r--', label='equispaced nodes'); ax[0].plot(xt, np.polynomial.chebyshev.chebval(xt, cc), 'b-.', label='Chebyshev nodes')
ax[0].plot(xe, f(xe), 'ro', ms=3); ax[0].set_ylim(-0.6, 1.4); ax[0].set_xlabel('$x$'); ax[0].set_ylabel('$p_{12}(x)$'); ax[0].legend(loc='lower center')
ax[1].semilogy(ds, tr, 'k-o', ms=3, label='training MSE'); ax[1].semilogy(ds, te, 'r--s', ms=3, label='test MSE'); ax[1].axhline(0.04, color='b', ls=':', label='noise variance $0.04$')
ax[1].set_xlabel('polynomial degree'); ax[1].set_ylabel('mean squared error'); ax[1].legend()
fs.save(fig, 'ch33_ml_poly', params=dict(deg=deg, n=30, noise=0.2))
