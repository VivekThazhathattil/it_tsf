"""Dyna-Q planning steps vs sample efficiency on a 6x9 maze (ml7, ch34)."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(__file__)); import figstyle as fs
import matplotlib.pyplot as plt
Hh, W = 6, 9; walls = {(1, 2), (2, 2), (3, 2), (4, 5), (0, 7), (1, 7), (2, 7)}; start, goal = (2, 0), (0, 8)
MV = [(-1, 0), (0, 1), (1, 0), (0, -1)]
def step(s, a):
    i, j = s[0]+MV[a][0], s[1]+MV[a][1]
    if not (0 <= i < Hh and 0 <= j < W) or (i, j) in walls: i, j = s
    return (i, j), float((i, j) == goal), (i, j) == goal
def run(nplan, seed, episodes=40, alpha=0.1, eps=0.1, gam=0.95):
    rng = np.random.default_rng(seed); Q = np.zeros((Hh, W, 4)); model = {}; steps = []; tot = 0
    for ep in range(episodes):
        s = start; t = 0
        while True:
            a = rng.integers(4) if rng.random() < eps else rng.choice(np.flatnonzero(Q[s] == Q[s].max()))
            s2, r, d = step(s, a); t += 1
            Q[s][a] += alpha*(r+(0 if d else gam*Q[s2].max())-Q[s][a]); model[(s, a)] = (s2, r, d)
            keys = list(model.keys())
            for _ in range(nplan):
                (ps, pa) = keys[rng.integers(len(keys))]; ps2, pr, pd = model[(ps, pa)]
                Q[ps][pa] += alpha*(pr+(0 if pd else gam*Q[ps2].max())-Q[ps][pa])
            s = s2
            if d or t > 3000: break
        steps.append(t)
    return np.array(steps)
fig, ax = plt.subplots(); res = {}
for i, n in enumerate([0, 5, 50]):
    m = np.mean([run(n, sd) for sd in range(20)], 0); res[n] = m; ax.plot(np.arange(1, 41), m, color='krb'[i], ls=fs.LS[i], label=f'$n={n}$ planning steps')
    print('n', n, 'steps in episodes 1,2,5,10,40:', m[0].round(0), m[1].round(0), m[4].round(0), m[9].round(1), m[39].round(1))
ax.set_yscale('log'); ax.set_xlabel('episode'); ax.set_ylabel('steps to reach the goal'); ax.legend()
fs.save(fig, 'ch34_ml_dyna', params=dict(runs=20, episodes=40, alpha=0.1, eps=0.1, gamma=0.95))
