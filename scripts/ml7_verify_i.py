import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(__file__)); from ml7_env import *
np.set_printoptions(precision=3, suppress=True)
rng = np.random.default_rng(41)
# (1) potential-based shaping vs distance-reduction bonus; deterministic 5x5, goal (0,4), start (4,0), gamma .99, reward +1 on entering goal only
P, Rw, term = gridworld(R=5, C=5, goal=(0, 4), trap=(4, 4), slip=0.0, step=0.0, rg=1.0, rt=0.0); n = 25; g = 0.99
def dist(s): i, j = divmod(s, 5); return abs(i-0)+abs(j-4)
def make(kind):
    R2 = Rw.copy()
    for s in range(n):
        for a in range(4):
            for t in range(n):
                if P[s, a, t] > 0 and not term[s]:
                    if kind == 'potential': R2[s, a, t] += g*(-dist(t))-(-dist(s)) if not term[t] else g*0-(-dist(s))   # phi(terminal)=0
                    if kind == 'bonus': R2[s, a, t] += 0.5 if dist(t) < dist(s) else 0.0
    return R2
for kind in ['none', 'potential', 'bonus']:
    R2 = Rw if kind == 'none' else make(kind)
    V, k, _ = value_iteration(P, R2, g, 1e-12); pol = q_from_v(P, R2, V, g).argmax(1)
    s = 20; path = [s]
    for _ in range(40):
        s = int(np.argmax(P[s, pol[s]])); path.append(s)
        if term[s]: break
    reach = term[path[-1]] and path[-1] == 4
    # true-reward value of that policy
    Vt = eval_policy(P, Rw, np.eye(4)[pol], g)[20]
    print(kind, 'VI iterations', k, 'optimal policy reaches goal:', reach, 'path length', len(path)-1, 'true-reward value at start %.3f' % Vt)
# learning speed with Q-learning (sparse vs potential shaped), 8x8 deterministic, count episodes until greedy path reaches the goal and stays
def qlearn_speed(shape, seed, R_=8, episodes=400, alpha=0.5, eps=0.2, g=0.99):
    r_ = np.random.default_rng(seed); Pm, Rm, tm = gridworld(R=R_, C=R_, goal=(0, R_-1), trap=(R_-1, R_-1), slip=0.0, step=0.0, rg=1.0, rt=0.0); N = R_*R_
    d = lambda s: divmod(s, R_)[0]+(R_-1-divmod(s, R_)[1]); Q = np.zeros((N, 4)); first = None
    for ep in range(episodes):
        s = (R_-1)*R_
        for t in range(300):
            a = r_.integers(4) if r_.random() < eps else r_.choice(np.flatnonzero(Q[s] == Q[s].max()))
            s2 = int(np.argmax(Pm[s, a])); r = Rm[s, a, s2]
            if shape: r += g*(0 if tm[s2] else -d(s2))-(-d(s))
            Q[s, a] += alpha*(r+(0 if tm[s2] else g*Q[s2].max())-Q[s, a]); s = s2
            if tm[s]: break
        # greedy test
        s = (R_-1)*R_; ok = False
        for t in range(2*R_*R_):
            s = int(np.argmax(Pm[s, Q[s].argmax()]))
            if tm[s]: ok = (s == R_-1); break
        if ok and first is None: first = ep+1
    return first if first is not None else episodes+1
for shape in [False, True]:
    fs_ = [qlearn_speed(shape, sd) for sd in range(30)]
    print('shaped' if shape else 'sparse', 'episodes until greedy policy first reaches goal: median', np.median(fs_), 'mean', np.mean(fs_), 'max', np.max(fs_))
# (2) sparse reward chain, 'left' resets to 0: expected steps of uniform random policy
for m in [5, 10, 20, 30]:
    print('m', m, 'expected steps for random exploration to reach goal', 2**(m+1)-2)
m = 10; T = []
for _ in range(2000):
    s = 0; t = 0
    while s < m:
        t += 1; s = s+1 if rng.random() < 0.5 else 0
    T.append(t)
print('simulated m=10 mean', np.mean(T), 'theory', 2**11-2)
# optimistic Q-learning on the chain (Q0 = 10, gamma .95, alpha .5): steps to first goal
def opt_chain(m, q0=10.0, g=0.95, alpha=0.5):
    Q = np.full((m+1, 2), q0); s = 0; t = 0
    while s < m:
        a = rng.choice(np.flatnonzero(Q[s] == Q[s].max())); s2 = s+1 if a == 1 else 0; r = 1.0 if s2 == m else 0.0
        Q[s, a] += alpha*(r+(0 if s2 == m else g*Q[s2].max())-Q[s, a]); s = s2; t += 1
        if t > 10**7: return t
    return t
for m in [5, 10, 20, 40]: print('optimistic init chain m', m, 'steps to first goal (median of 20)', np.median([opt_chain(m) for _ in range(20)]))
# (3) Goodhart / best-of-n with heavy-tailed proxy error
for name, err in [('gaussian error sd 1', lambda s: rng.normal(0, 1, s)), ('student-t df=1.5 error', lambda s: rng.standard_t(1.5, s))]:
    out = []
    for nn in [1, 10, 100, 1000, 10000, 100000]:
        reps = 2000 if nn <= 1000 else 300
        tr = []; 
        for _ in range(reps):
            x = rng.normal(0, 1, nn); pr = x+err(nn); tr.append(x[pr.argmax()])
        out.append((nn, np.mean(tr).round(3), (np.std(tr)/np.sqrt(reps)).round(3)))
    print(name, out)
# (4) REINFORCE seed variance on the 5x5 slippery grid
P, Rw, term = gridworld(); g = 0.9; n = 25
Vs, _, _ = value_iteration(P, Rw, g, 1e-12)
def sm(th): z = np.exp(th-th.max(1, keepdims=True)); return z/z.sum(1, keepdims=True)
finals = []
for seed in range(30):
    r_ = np.random.default_rng(seed); th = np.zeros((n, 4)); b = np.zeros(n); cnt = np.ones(n)
    for ep in range(600):
        pi = sm(th); s = 20; tr = []
        for t in range(60):
            a = r_.choice(4, p=pi[s]); s2 = r_.choice(n, p=P[s, a]); tr.append((s, a, Rw[s, a, s2])); s = s2
            if term[s]: break
        G = 0
        for (s, a, r) in reversed(tr):
            G = r+g*G; adv = G-b[s]; b[s] += (G-b[s])/cnt[s]**0.5/5 if False else 0.05*(G-b[s])
            sc = -pi[s].copy(); sc[a] += 1; th[s] += 0.05*adv*sc
    finals.append(eval_policy(P, Rw, sm(th), g)[20])
f = np.array(finals); print('REINFORCE 30 seeds after 600 episodes: V*', Vs[20].round(2), 'min %.2f 10th %.2f median %.2f 90th %.2f max %.2f' % (f.min(), np.percentile(f, 10), np.median(f), np.percentile(f, 90), f.max()))
