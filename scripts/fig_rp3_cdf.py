"""CDFs of the discrete (pmf 1/2,1/4,1/4 on 1,2,3) and mixed (atom 1/2 at 0 + uniform mass 1/2 on (0,1/2)) examples, with Monte Carlo check."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
rng = np.random.default_rng(3); n = 200000
# discrete
xs = rng.choice([1, 2, 3], size=n, p=[.5, .25, .25])
fig, ax = plt.subplots()
pts = [1, 2, 3]; F = [.5, .75, 1.]
edges = [-0.5] + pts + [4.5]; lv = [0.] + F
for i in range(4):
    ax.plot([edges[i], edges[i+1]], [lv[i]]*2, 'k-')
ax.plot(pts, F, 'ko', ms=5); ax.plot(pts, [0, .5, .75], 'ko', mfc='w', ms=5)
xx = np.linspace(-0.5, 4.5, 400); ax.plot(xx, [np.mean(xs <= x) for x in xx], 'r--', lw=1, label='empirical, $2\\times10^5$ samples')
ax.plot([], [], 'k-', label='exact $F_X(x)$'); ax.set_xlabel('$x$'); ax.set_ylabel('$F_X(x)=P(X\\leq x)$'); ax.legend(loc='lower right'); ax.set_ylim(-0.05, 1.1)
fs.save(fig, 'ch20_rp_cdf_discrete', source_data=['analytic + Monte Carlo seed 3'], params=dict(n=n))
# mixed
atom = rng.random(n) < .5; xm = np.where(atom, 0., rng.uniform(0, .5, n))
fig, ax = plt.subplots()
x1 = np.linspace(0, .5, 100)
ax.plot([-.3, 0], [0, 0], 'k-'); ax.plot([0, 0], [0, .5], 'k:'); ax.plot(x1, x1 + .5, 'k-'); ax.plot([.5, 1.0], [1, 1], 'k-')
ax.plot([0], [.5], 'ko', ms=5); ax.plot([0], [0], 'ko', mfc='w', ms=5)
xx = np.linspace(-.3, 1, 600); ax.plot(xx, [np.mean(xm <= x) for x in xx], 'r--', lw=1, label='empirical, $2\\times10^5$ samples')
ax.plot([], [], 'k-', label='exact $F(x)$'); ax.set_xlabel('$x$'); ax.set_ylabel('$F(x)=P(X\\leq x)$'); ax.legend(loc='lower right'); ax.set_ylim(-0.05, 1.1)
fs.save(fig, 'ch20_rp_cdf_mixed', source_data=['analytic + Monte Carlo seed 3'], params=dict(n=n))
