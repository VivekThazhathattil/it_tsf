import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(__file__)); from ml7_env import *
rng = np.random.default_rng(31)
# larger noisier grid so that off-path states matter
P, Rw, term = gridworld(R=8, C=8, goal=(0, 7), trap=(3, 3), slip=0.2, step=-1.0); g = 0.95; n = 64; s0 = 56
Vs, _, _ = value_iteration(P, Rw, g, 1e-12); pistar = q_from_v(P, Rw, Vs, g).argmax(1)
def rollout(pol, T=60, expert_mix=0.0):
    s = s0; vis = []
    for t in range(T):
        vis.append(s); a = pistar[s] if rng.random() < expert_mix else pol[s]
        s = rng.choice(n, p=P[s, a])
        if term[s]: break
    return vis
def learner(labels):    # majority expert label, default action 0 for unlabelled states
    pol = np.zeros(n, int)
    for s, v in labels.items(): pol[s] = max(set(v), key=v.count)
    return pol
def value(pol): return eval_policy(P, Rw, np.eye(4)[pol], g)[s0]
print('V*(start)', Vs[s0].round(2))
res = {}
for K in [2, 5, 10]:
    out = {'bc': [], 'dag1': [], 'dag3': [], 'dag10': []}
    for rep in range(200):
        lab = {}
        for _ in range(K):
            for s in rollout(pistar): lab.setdefault(s, []).append(pistar[s])
        pol = learner(lab); out['bc'].append(value(pol))
        lab2 = {k: list(v) for k, v in lab.items()}   # DAgger: same initial data
        for it in range(1, 11):
            pol = learner(lab2)
            for _ in range(K):
                for s in rollout(pol): lab2.setdefault(s, []).append(pistar[s])
            if it in (1, 3, 10): out['dag%d' % it].append(value(learner(lab2)))
    print('K', K, {k: (np.mean(v).round(2), np.percentile(v, 10).round(2)) for k, v in out.items()}, '(mean, 10th pct)')
# (3) matching pennies: simultaneous gradient ascent vs fictitious play / optimistic
A = np.array([[1, -1], [-1, 1.0]])   # row player gets A, column gets -A
x, y = 0.6, 0.5; eta = 0.05; traj = [(x, y)]
for t in range(2000):
    gx = (A@np.array([y, 1-y]))@np.array([1, -1]); gy = -(np.array([x, 1-x])@A)@np.array([1, -1])
    x = np.clip(x+eta*gx, 0, 1); y = np.clip(y+eta*gy, 0, 1); traj.append((x, y))
traj = np.array(traj); print('GDA matching pennies final (x,y)', traj[-1], 'dist from (0.5,0.5) at t=0,100,500,2000', [np.hypot(*(traj[t]-0.5)).round(3) for t in (0, 100, 500, 2000)])
# average iterate
print('time-average of iterates', traj.mean(0))
# optimistic GDA
x, y = 0.6, 0.5; gx_p = gy_p = 0; tr2 = [(x, y)]
for t in range(2000):
    gx = (A@np.array([y, 1-y]))@np.array([1, -1]); gy = -(np.array([x, 1-x])@A)@np.array([1, -1])
    x = np.clip(x+eta*(2*gx-gx_p), 0, 1); y = np.clip(y+eta*(2*gy-gy_p), 0, 1); gx_p, gy_p = gx, gy; tr2.append((x, y))
tr2 = np.array(tr2); print('optimistic GDA final', tr2[-1], 'dist', np.hypot(*(tr2[-1]-0.5)).round(4))
# fictitious play
cx = np.array([1.0, 1.0]); cy = np.array([1.0, 1.0])
for t in range(5000):
    px = cx/cx.sum(); py = cy/cy.sum()
    ax_ = np.argmax(A@py); ay = np.argmax(-(px@A)); cx[ax_] += 1; cy[ay] += 1
print('fictitious play empirical freq', cx/cx.sum(), cy/cy.sum())
# independent Q-learning in iterated prisoner's dilemma (stateless, eps-greedy): converge to defect
R = np.array([[3, 0], [5, 1]])   # row: action0=C, 1=D
q1 = np.zeros(2); q2 = np.zeros(2); fin = []
for run in range(50):
    q1 = np.zeros(2); q2 = np.zeros(2)
    for t in range(20000):
        a1 = rng.integers(2) if rng.random() < 0.1 else q1.argmax(); a2 = rng.integers(2) if rng.random() < 0.1 else q2.argmax()
        q1[a1] += 0.05*(R[a1, a2]-q1[a1]); q2[a2] += 0.05*(R[a2, a1]-q2[a2])
    fin.append((q1.argmax(), q2.argmax()))
print('IQL stateless PD: fraction both defect', np.mean([f == (1, 1) for f in fin]))
