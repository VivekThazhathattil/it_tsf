import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(__file__)); from ml7_env import *
np.set_printoptions(precision=3, suppress=True)
rng = np.random.default_rng(21)
P, Rw, term = gridworld(); g = 0.9; n = 25
Vs, _, _ = value_iteration(P, Rw, g, 1e-12); Qs = q_from_v(P, Rw, Vs, g); pistar = Qs.argmax(1)
def collect(N, eps_b):
    cnt = np.zeros((n, 4, n)); rsum = np.zeros((n, 4)); nsa = np.zeros((n, 4))
    for _ in range(N):
        s = rng.integers(n)
        while term[s]: s = rng.integers(n)
        a = rng.integers(4) if rng.random() < eps_b else pistar[s]
        s2 = rng.choice(n, p=P[s, a]); cnt[s, a, s2] += 1; nsa[s, a] += 1; rsum[s, a] += Rw[s, a, s2]
    return cnt, rsum, nsa
def solve(cnt, rsum, nsa, mode, beta=3.0, iters=500):
    seen = nsa > 0; Ph = np.where(seen[..., None], cnt/np.maximum(nsa, 1)[..., None], 0); rh = np.where(seen, rsum/np.maximum(nsa, 1), 0)
    V = np.zeros(n); 
    for _ in range(iters):
        Q = rh+g*Ph@V
        if mode == 'naive': Q = np.where(seen, Q, 0.0)                      # unseen pairs keep the initial value 0
        elif mode == 'lcb': Q = np.where(seen, Q-beta/np.sqrt(np.maximum(nsa, 1)), -50.0)
        elif mode == 'mask': Q = np.where(seen, Q, -1e9)
        V = Q.max(1); V[term] = 0
    Q = rh+g*Ph@V
    Q = np.where(seen, Q, {'naive': 0.0, 'lcb': -50.0, 'mask': -1e9}[mode])
    # unvisited states: have no seen actions in mask mode -> pick any
    pol = Q.argmax(1); return V, pol
for N, eb in [(200, 0.3), (600, 0.3), (2000, 0.3), (600, 1.0)]:
    res = {m: [] for m in ['naive', 'lcb', 'mask', 'bc']}; est = {m: [] for m in res}; cov = []
    for rep in range(200):
        cnt, rsum, nsa = collect(N, eb); cov.append((nsa[~term] > 0).mean())
        for m in res:
            if m == 'bc': pol = nsa.argmax(1); Vh = np.nan
            else: Vh, pol = solve(cnt, rsum, nsa, m)
            pi = np.eye(4)[pol]; Vp = eval_policy(P, Rw, pi, g); res[m].append(Vp[20]); est[m].append(Vh[20] if m != 'bc' else np.nan)
    print('N', N, 'eps_b', eb, 'coverage of (s,a)', np.mean(cov).round(2), '| V* start %.2f' % Vs[20])
    for m in res: print('   %-6s true value of learned policy (start) mean %.2f  5th pct %.2f | self-estimate %.2f' % (m, np.mean(res[m]), np.percentile(res[m], 5), np.nanmean(est[m]) if m != 'bc' else np.nan))
# (2) BC vs DAgger on a 'tightrope' corridor: states 0..L, expert action 'right'; wrong action at state sends to a failure state absorbing cost 1/step
def bc_cost(T, eps): return sum(1-(1-eps)**(t+1) for t in range(T))
for T in [10, 30, 100]:
    print('T', T, 'BC cost (eps=0.02) %.2f  eps*T^2/2 = %.2f  DAgger bound eps*T = %.2f' % (bc_cost(T, 0.02), 0.02*T*T/2, 0.02*T))
