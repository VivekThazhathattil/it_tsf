"""Fig: GP regression posterior for three length scales, with 95% bands."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
rng = np.random.default_rng(0); xs = np.sort(rng.uniform(0, 10, 12)); xs = xs[(xs < 4) | (xs > 6)]; ys = np.sin(xs)+0.1*rng.normal(size=len(xs)); xq = np.linspace(-2, 12, 400)
k = lambda a, b, l: np.exp(-0.5*(a[:, None]-b[None])**2/l**2); sn = 0.1
fig, ax = plt.subplots(1, 3, figsize=(10, 2.9), sharey=True)
for a, l in zip(ax, [0.3, 1.5, 6.0]):
    K = k(xs, xs, l)+sn**2*np.eye(len(xs)); ks = k(xq, xs, l); mu = ks@np.linalg.solve(K, ys); var = 1-np.einsum('ij,ji->i', ks, np.linalg.solve(K, ks.T)); sd = np.sqrt(np.maximum(var, 0))
    lml = -0.5*ys@np.linalg.solve(K, ys)-0.5*np.linalg.slogdet(K)[1]-0.5*len(xs)*np.log(2*np.pi)
    a.fill_between(xq, mu-1.96*sd, mu+1.96*sd, color='c', alpha=0.4); a.plot(xq, mu, 'r-'); a.plot(xq, np.sin(xq), 'k:'); a.plot(xs, ys, 'bo', ms=3)
    a.set_xlabel('$x$'); a.text(0.03, 0.04, f'$\\ell={l}$, ln evidence $={lml:.1f}$', transform=a.transAxes, fontsize=8)
ax[0].set_ylabel('$y$'); ax[0].set_ylim(-3, 3)
fs.save(fig, 'ch33_ml_gp', params=dict(noise=sn, ells=[0.3, 1.5, 6.0]))
