"""Snakes and ladders on 9 squares (ladders 2->7, 3->5; snakes 6->1, 8->4; step 1 or 2 w.p. 1/2): distribution of the number of turns."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
jump = {2: 7, 3: 5, 6: 1, 8: 4}; rng = np.random.default_rng(11); n = 200000
def turns():
    s = 1; t = 0
    while s != 9:
        s = min(9, s + (1 if rng.random() < .5 else 2)); s = jump.get(s, s); t += 1
    return t
T = np.array([turns() for _ in range(n)]); print('mean', T.mean(), 'max', T.max())
S = np.zeros((9, 9))
for s in range(1, 9):
    for d in (1, 2): S[s-1, jump.get(min(9, s+d), min(9, s+d))-1] += .5
Q = S[:8, :8]; dist = np.zeros(8); dist[0] = 1; pm = []
for k in range(60):
    pm.append(dist @ S[:8, 8]); dist = dist @ Q
pm = np.array(pm); print('exact mean', (np.arange(1, 61)*pm).sum(), pm.sum())
fig, ax = plt.subplots(); k = np.arange(1, 41)
ax.bar(k-0.2, [np.mean(T == j) for j in k], 0.4, color='0.6', label='simulation, $2\\times10^5$ games')
ax.plot(k+0.0, pm[:40], 'ro', ms=4, label='exact $P(T=k)$'); ax.axvline(7, color='b', ls='--', lw=1, label='mean $=7$')
ax.set_xlabel('number of turns $k$'); ax.set_ylabel('$P(T=k)$'); ax.set_xlim(0, 41); ax.legend(loc='upper right')
fs.save(fig, 'ch02_rp_snakes', source_data=['analytic + Monte Carlo seed 11'], params=dict(n=n))
