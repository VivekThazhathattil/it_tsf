import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(__file__)); from ml7_env import *
np.set_printoptions(precision=4, suppress=True)
rng = np.random.default_rng(2)
# (1) reward-to-go vs full return variance, T independent steps, shared logit, 2 actions
for T in [1, 5, 10, 20, 50]:
    N = 40000; a = rng.integers(0, 2, (N, T)); sc = np.where(a == 1, 0.5, -0.5)   # d log pi / d theta at pi=.5
    r = np.where(a == 1, 1.0, -1.0)+rng.normal(0, 1, (N, T))
    full = (sc*r.sum(1, keepdims=True)).sum(1)
    rtg = (sc*np.cumsum(r[:, ::-1], 1)[:, ::-1]).sum(1)
    print('T', T, 'mean full', full.mean().round(3), 'rtg', rtg.mean().round(3), 'true', 0.5*T, 'var full', full.var().round(2), 'var rtg', rtg.var().round(2))
# (2) GAE bias/variance vs lambda on gridworld with noisy critic
P, Rw, term = gridworld(); g = 0.95; n = 25
Vs, _, _ = value_iteration(P, Rw, g, 1e-12)
pi = np.full((n, 4), 0.25); V = eval_policy(P, Rw, pi, g); Q = q_from_v(P, Rw, V, g)
s0 = 20; Atrue = Q[s0]-V[s0]
for crit_noise, label in [(0.0, 'exact critic'), (2.0, 'noisy critic sd 2'), (-1, 'biased critic V+3')]:
    Vh = V.copy()
    if crit_noise > 0: Vh = V+rng.normal(0, crit_noise, n)
    if crit_noise < 0: Vh = V+3.0
    Vh[term] = 0
    res = {}
    for lam in [0, 0.3, 0.6, 0.9, 0.95, 1.0]:
        est = []
        for _ in range(6000):
            a0 = rng.integers(4); s = s0; deltas = []; first = True; a = a0; done = False
            # roll out with first action a0 then policy
            while True:
                s2 = rng.choice(n, p=P[s, a]); r = Rw[s, a, s2]
                d = r+g*(0 if term[s2] else Vh[s2])-Vh[s]; deltas.append(d)
                s = s2
                if term[s] or len(deltas) > 200: break
                a = rng.integers(4)
            deltas = np.array(deltas); w = (g*lam)**np.arange(len(deltas)); est.append((w*deltas).sum())
        est = np.array(est); 
        # A^(a0) averaged over a0 uniform equals E over a0; compare to A^pi(s0,a0) averaged = 0, so use E[ A_hat ] - per-a0 handled by comparing mean abs? use pooled: bias wrt true advantage requires per-action.
        res[lam] = est
    # recompute per-action properly
    out = []
    for lam in [0, 0.3, 0.6, 0.9, 0.95, 1.0]:
        b = []; sd = []
        for a0 in range(4):
            e = []
            for _ in range(3000):
                s = s0; a = a0; deltas = []
                while True:
                    s2 = rng.choice(n, p=P[s, a]); r = Rw[s, a, s2]
                    deltas.append(r+g*(0 if term[s2] else Vh[s2])-Vh[s]); s = s2
                    if term[s] or len(deltas) > 200: break
                    a = rng.integers(4)
                deltas = np.array(deltas); e.append(((g*lam)**np.arange(len(deltas))*deltas).sum())
            e = np.array(e); b.append(e.mean()-(Q[s0, a0]-V[s0])); sd.append(e.std())
        out.append((lam, np.sqrt(np.mean(np.square(b))), np.mean(sd)))
    print(label); [print('  lam %.2f rms bias %.3f mean sd %.3f' % o) for o in out]
