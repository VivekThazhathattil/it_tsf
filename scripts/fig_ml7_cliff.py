"""SARSA vs Q-learning on cliff walking, and maximization bias (ml7, ch34)."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(__file__)); import figstyle as fs
import matplotlib.pyplot as plt
rng = np.random.default_rng(11)
Hh, W = 4, 12; MV = [(-1, 0), (0, 1), (1, 0), (0, -1)]
def step(s, a):
    i, j = divmod(s, W); di, dj = MV[a]; i = min(max(i+di, 0), Hh-1); j = min(max(j+dj, 0), W-1)
    if i == 3 and 1 <= j <= 10: return 3*W, -100.0, False
    return i*W+j, -1.0, (i == 3 and j == 11)
def eps_greedy(Q, s, eps):
    if rng.random() < eps: return rng.integers(4)
    q = Q[s]; return rng.choice(np.flatnonzero(q == q.max()))
def run(alg, episodes=500, alpha=0.5, eps=0.1):
    Q = np.zeros((Hh*W, 4)); ret = []
    for ep in range(episodes):
        s = 3*W; a = eps_greedy(Q, s, eps); G = 0
        for t in range(2000):
            s2, r, done = step(s, a); G += r; a2 = eps_greedy(Q, s2, eps)
            tgt = r+(0 if done else (Q[s2, a2] if alg == 'sarsa' else Q[s2].max()))
            Q[s, a] += alpha*(tgt-Q[s, a]); s, a = s2, a2
            if done: break
        ret.append(G)
    return np.array(ret), Q
def greedy_path(Q):
    s = 3*W; path = [s]
    for _ in range(60):
        s, r, d = step(s, Q[s].argmax()); path.append(s)
        if d or r == -100: break
    return path
n = 100; out = {}
for alg in ['sarsa', 'qlearn']:
    rs = []; Qs = []
    for _ in range(n): r, Q = run(alg); rs.append(r); Qs.append(Q)
    out[alg] = (np.mean(rs, 0), Qs)
    paths = [len(greedy_path(Q)) for Q in Qs if greedy_path(Q)[-1] == 47]
    safe = np.mean([greedy_path(Q)[-1] == 47 and min(p//W for p in greedy_path(Q)) <= 1 for Q in Qs])
    print(alg, 'online return last 100 episodes mean', out[alg][0][-100:].mean().round(2), 'greedy path reaches goal fraction', np.mean([greedy_path(Q)[-1] == 47 for Q in Qs]), 'mean greedy path length', np.mean(paths), 'fraction using row 0/1 (safe)', safe)
# maximization bias: A->{right (r=0, terminal), left -> B}; B has 10 actions with reward N(-0.1,1), then terminal
def maxbias(double, episodes=300, alpha=0.1, eps=0.1, runs=2000):
    left = np.zeros(episodes)
    for r_ in range(runs):
        QA = np.zeros((2, 2)); QB = np.zeros((2, 10))     # table index 0/1 for double
        for ep in range(episodes):
            Qa = QA.sum(0) if double else QA[0]
            a = rng.integers(2) if rng.random() < eps else rng.choice(np.flatnonzero(Qa == Qa.max()))
            left[ep] += (a == 0)
            if a == 1:
                k = rng.integers(2) if double else 0; QA[k, 1] += alpha*(0-QA[k, 1]); continue
            # left: to B with reward 0
            Qb = (QB.sum(0)) if double else QB[0]
            b = rng.integers(10) if rng.random() < eps else rng.choice(np.flatnonzero(Qb == Qb.max()))
            rew = rng.normal(-0.1, 1)
            if not double:
                QB[0, b] += alpha*(rew-QB[0, b]); QA[0, 0] += alpha*(0+QB[0].max()-QA[0, 0])
            else:
                k = rng.integers(2); o = 1-k
                QB[k, b] += alpha*(rew-QB[k, b]); bstar = QB[k].argmax(); QA[k, 0] += alpha*(0+QB[o, bstar]-QA[k, 0])
    return left/runs
ql = maxbias(False); dq = maxbias(True)
print('P(left) first 100 episodes: Q-learning %.3f double %.3f ; last 100: %.3f %.3f ; optimal eps-greedy floor 0.05' % (ql[:100].mean(), dq[:100].mean(), ql[-100:].mean(), dq[-100:].mean()))
fig, ax = plt.subplots(1, 2, figsize=(8, 3.1))
for i, (alg, lab) in enumerate([('sarsa', 'SARSA'), ('qlearn', 'Q-learning')]):
    ax[0].plot(np.convolve(out[alg][0], np.ones(10)/10, 'valid'), color='kr'[i], ls=fs.LS[i], label=lab)
ax[0].set_ylim(-100, 0); ax[0].set_xlabel('episode'); ax[0].set_ylabel('online return per episode'); ax[0].legend(loc='lower right')
ax[1].plot(ql, 'r--', label='Q-learning'); ax[1].plot(dq, 'k-', label='double Q-learning'); ax[1].axhline(0.05, color='b', ls=':')
ax[1].set_xlabel('episode'); ax[1].set_ylabel('fraction choosing left in A'); ax[1].legend(loc='center right')
fs.save(fig, 'ch34_ml_cliff', params=dict(runs=n, seed=11, alpha=0.5, eps=0.1))
