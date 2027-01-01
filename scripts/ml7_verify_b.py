import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(__file__)); from ml7_env import *
np.set_printoptions(precision=5, suppress=True)
rng = np.random.default_rng(1)
P, Rw, term = gridworld(); g = 0.9; n = 25
mu0 = np.zeros(n); mu0[20] = 1
def softmax(th): z = np.exp(th-th.max(1, keepdims=True)); return z/z.sum(1, keepdims=True)
def J(th): return mu0@eval_policy(P, Rw, softmax(th), g)
th = rng.normal(0, 0.5, (n, 4)); pi = softmax(th)
V = eval_policy(P, Rw, pi, g); Q = q_from_v(P, Rw, V, g)
Ppi = np.einsum('sa,sat->st', pi, P)
d = mu0@np.linalg.inv(np.eye(n)-g*Ppi)            # discounted visitation sum_t g^t Pr(s_t=s)
d_und = mu0@np.linalg.inv(np.eye(n)-0.999*Ppi)    # almost undiscounted (terminal absorbing so finite)
def grad(w):
    gr = np.zeros((n, 4))
    for s in range(n):
        for b in range(4):   # d log pi(a)/d th_b = 1[a=b]-pi(b)
            gr[s, b] = w[s]*np.sum(pi[s]*((np.arange(4) == b)-pi[s, b])*Q[s])
    return gr
gt = grad(d); gu = grad(d_und)
fd = np.zeros((n, 4)); h = 1e-6
for s in range(n):
    for b in range(4):
        t2 = th.copy(); t2[s, b] += h; t1 = th.copy(); t1[s, b] -= h; fd[s, b] = (J(t2)-J(t1))/(2*h)
print('max |PG thm - FD|', abs(gt-fd).max(), 'max |fd|', abs(fd).max())
cos = lambda a, b: (a*b).sum()/np.linalg.norm(a)/np.linalg.norm(b)
print('cos(undiscounted-weight grad, true)', cos(gu, fd), ' norm ratio', np.linalg.norm(gu)/np.linalg.norm(fd))
# reward-to-go vs total return variance on sampled trajectories: gradient estimate variance
def sample(pi, T=60):
    s = 20; traj = []
    for t in range(T):
        a = rng.choice(4, p=pi[s]); s2 = rng.choice(n, p=P[s, a]); r = Rw[s, a, s2]; traj.append((s, a, r)); s = s2
        if term[s]: break
    return traj
def est(traj, mode, b=None):
    gr = np.zeros((n, 4)); rs = np.array([x[2] for x in traj]); T = len(rs)
    disc = g**np.arange(T)
    for t, (s, a, r) in enumerate(traj):
        G = (disc[t:]*rs[t:]).sum()/g**t if mode == 'rtg' else (disc*rs).sum()
        if b is not None: G -= b[s]
        sc = -pi[s].copy(); sc[a] += 1; gr[s] += sc*G*g**t   # include gamma^t for exactness
    return gr
for mode, bb in [('full', None), ('rtg', None), ('rtg', V)]:
    E = np.array([est(sample(pi), mode, bb).ravel() for _ in range(4000)])
    print(mode, 'baseline' if bb is not None else 'none', 'bias vs true', np.abs(E.mean(0)-fd.ravel()).max(), 'mean per-coordinate var', E.var(0).mean(), 'total var', E.var(0).sum())
