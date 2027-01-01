"""Ruin probability h_i for the gambler's ruin with infinite casino (p>q: (q/p)^i; p<=q: 1), vs truncated exact formula and simulation."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
rng = np.random.default_rng(7)
i = np.arange(0, 21); fig, ax = plt.subplots()
for p, c, ls in [(.6, 'k', '-'), (.55, 'r', '--'), (.5, 'b', '-.'), (.45, 'g', ':')]:
    r = (1-p)/p; h = np.minimum(1, r**i) if p > .5 else np.ones_like(i, float)
    ax.plot(i, h, c+ls, marker='o', ms=3, label='$p=%.2f$' % p)
# simulation check, p=0.6
def sim(s, p, cap=150, maxit=3000):
    for _ in range(maxit):
        if s == 0: return 1
        if s >= cap: return 0
        s += 1 if rng.random() < p else -1
    return 0
sm = [np.mean([sim(s, .6) for _ in range(6000)]) for s in (1, 3, 6, 10)]
print('sim p=.6', sm, [(2/3)**s for s in (1, 3, 6, 10)])
ax.plot([1, 3, 6, 10], sm, 'ms', mfc='none', ms=7, label='simulation, $p=0.60$')
ax.set_xlabel('initial fortune $i$ (pounds)'); ax.set_ylabel('ruin probability $h_i$'); ax.legend(loc='center right'); ax.set_ylim(-0.03, 1.08)
fs.save(fig, 'ch02_rp_ruin', source_data=['analytic + Monte Carlo seed 7'], params=dict(sims=6000))
