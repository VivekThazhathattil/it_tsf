import numpy as np
np.set_printoptions(precision=4, suppress=True)
rng = np.random.default_rng(5)
# (1) 19-state random walk (Sutton-Barto style): MC vs TD(0) vs n-step, true V = linspace; reward +1 at right end, 0 left, gamma=1
n = 19; true = np.arange(1, n+1)/(n+1)
def episode():
    s = n//2; traj = [s]
    while 0 <= s < n:
        s += rng.choice([-1, 1]); traj.append(s)
    return traj, (1.0 if s == n else 0.0)
eps = [episode() for _ in range(20000)]
def rms(V): return np.sqrt(np.mean((V-true)**2))
for alpha in [0.01, 0.03, 0.1, 0.3]:
    for name in ['MC', 'TD0']:
        errs = []
        for run in range(100):
            V = np.full(n, 0.5)
            for traj, R in eps[run*100:run*100+10]:    # 10 episodes
                if name == 'MC':
                    for s in traj[:-1]: V[s] += alpha*(R-V[s])
                else:
                    for k in range(len(traj)-1):
                        s, s2 = traj[k], traj[k+1]; tgt = (R if s2 == n else 0.0) if s2 in (-1, n) else V[s2]
                        V[s] += alpha*(tgt-V[s])
            errs.append(rms(V))
        print('alpha', alpha, name, 'rms error after 10 episodes (mean of 100 runs)', np.mean(errs).round(4))
# first-visit vs every-visit and bias: 2-state example where a state is revisited
# state A: stay w.p. 0.5 (reward 0), else terminate with reward 1 -> V(A) = 1 under gamma=1 (certain termination), episode length geometric
def ep2():
    L = 0
    while rng.random() < 0.5: L += 1
    return L+1  # number of visits to A in the episode (reward 1 at end)
N = 200000; fv = []; ev_num = 0; ev_den = 0; ev_est_single = []
for _ in range(N):
    k = ep2(); fv.append(1.0)   # first-visit return =1 (gamma=1)
    ev_est_single.append(1.0)
# use reward -1 per step except terminate with 0: return from j-th visit = -(k-j) ; V(A) = -1 (E steps=1 additional)
fv = []; evs = []
for _ in range(N):
    k = ep2(); rets = [-(k-j) for j in range(1, k+1)]; fv.append(rets[0]); evs.append(np.mean(rets))
print('V(A) true', -1.0, 'first-visit mean', np.mean(fv).round(4), 'every-visit per-episode-average mean', np.mean(evs).round(4))
# every-visit pooled over many episodes: sum returns / total visits (consistent) vs per-episode average (biased)
tot = 0; cnt = 0
for _ in range(N):
    k = ep2(); tot += sum(-(k-j) for j in range(1, k+1)); cnt += k
print('every-visit pooled', tot/cnt)
# per-episode estimate with a single episode (N=1): E[evs]
# (2) importance sampling: ordinary vs weighted, variance vs horizon. Chain of T steps, 2 actions, reward +1 if action 1 at each step
for T in [1, 5, 10, 20, 40]:
    pb, pt = 0.5, 0.9     # behaviour P(a=1), target P(a=1)
    M = 100; ests_o = []; ests_w = []
    true = T*pt
    for rep in range(2000):
        a = rng.random((M, T)) < pb; rew = a.sum(1).astype(float)
        w = np.prod(np.where(a, pt/pb, (1-pt)/(1-pb)), 1)
        ests_o.append((w*rew).mean()); ests_w.append((w*rew).sum()/w.sum())
    ests_o = np.array(ests_o); ests_w = np.array(ests_w)
    print('T', T, 'true', true, 'ordinary mean %.3f sd %.3f | weighted mean %.3f sd %.3f' % (ests_o.mean(), ests_o.std(), ests_w.mean(), ests_w.std()))
# variance of ordinary IS weight analytically: E[w^2] = ((pt^2/pb + (1-pt)^2/(1-pb)))^T
for T in [1, 10, 40, 100]:
    print('T', T, 'E[w^2] =', (0.9**2/0.5+0.1**2/0.5)**T)
