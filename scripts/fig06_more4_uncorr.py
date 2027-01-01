import numpy as np, figstyle as fs
from scipy.integrate import trapezoid
plt = fs.plt
rng = np.random.default_rng(3)
xs = np.linspace(-8, 8, 4001)
def mi(sig):
    ys = np.linspace(-6-8*sig, 30+8*sig, 9001)
    phi = np.exp(-xs**2/2)/np.sqrt(2*np.pi)
    K = np.exp(-(ys[:, None]-xs[None, :]**2)**2/(2*sig**2))/np.sqrt(2*np.pi*sig**2)
    py = trapezoid(K*phi[None, :], xs, axis=1); py = np.maximum(py, 1e-300)
    hy = -trapezoid(py*np.log2(py), ys); return hy - 0.5*np.log2(2*np.pi*np.e*sig**2), trapezoid(py, ys)
S = np.array([0.1, 0.2, 0.3, 0.5, 0.75, 1, 1.5, 2, 3, 5]); M = [mi(s)[0] for s in S]
for s, m in zip(S, M): print(s, m)
print('norm check', mi(0.5)[1])
n = 2000; X = rng.standard_normal(n); Y = X**2 + 0.5*rng.standard_normal(n)
print('sample corr', np.corrcoef(X, Y)[0, 1])
fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 3.1))
a1.plot(X[:800], Y[:800], 'k.', ms=2); a1.set_xlabel("$x$ (velocity fluctuation, unit variance)"); a1.set_ylabel(r"$y=x^2+0.5\,z$")
a2.semilogx(S, M, 'ko-', ms=3, label='true $I(X;Y)$'); a2.axhline(0, color='r', ls='--', label=r'Gaussian formula with $\rho=0$')
a2.set_xlabel(r'noise level $\sigma$ in $Y=X^2+\sigma Z$'); a2.set_ylabel('bit'); a2.legend(loc='upper right', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch06_more4_uncorr')
