"""Mutual giant component of two interdependent ER layers (full dependency) after random removal of a fraction 1-p of nodes."""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
import numpy as np, networkx as nx, figstyle as fs, matplotlib.pyplot as plt
from scipy.optimize import brentq
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
N = 100000; k = 4.0; rng = np.random.default_rng(1)
def er(seed):
    g = nx.fast_gnp_random_graph(N, k / (N - 1), seed=seed); return csr_matrix(nx.to_scipy_sparse_array(g))
GA, GB = er(1), er(2)
def giant(G, alive):
    idx = np.where(alive)[0]; sub = G[idx][:, idx]; nc, lab = connected_components(sub, directed=False)
    out = np.zeros(N, bool)
    if len(idx) == 0: return out
    big = np.argmax(np.bincount(lab)); out[idx[lab == big]] = True; return out
def mutual(p, seed):
    alive = np.random.default_rng(seed).random(N) < p; steps = 0
    while True:
        new = giant(GB, giant(GA, alive)); steps += 1
        if new.sum() == alive.sum(): return alive.mean(), steps
        alive = new
def theory(p):
    f = lambda x: x - p * (1 - np.exp(-k * x)) ** 2
    xs = np.linspace(1e-6, 1, 20001); v = f(xs); r = [brentq(f, xs[i], xs[i + 1]) for i in np.where(v[:-1] * v[1:] < 0)[0]]
    return max(r) if r else 0.0
def single(p):
    f = lambda x: x - p * (1 - np.exp(-k * x)); xs = np.linspace(1e-6, 1, 20001); v = f(xs); r = [brentq(f, xs[i], xs[i + 1]) for i in np.where(v[:-1] * v[1:] < 0)[0]]
    return max(r) if r else 0.0
ps = np.linspace(0.45, 1, 30); sim = []; st = []
for i, p in enumerate(ps): m, s = mutual(p, i); sim.append(m); st.append(s)
pt = np.linspace(0.3, 1, 400)
fig, ax = plt.subplots()
ax.plot(pt, [theory(p) for p in pt], 'k-', label='theory, two interdependent layers')
ax.plot(ps, sim, 'ro', mfc='none', label='simulation, $N=10^5$')
ax.plot(pt, [single(p) for p in pt], 'b--', label='single layer (theory)')
ax.set_xlabel(r'fraction $p$ of nodes kept initially'); ax.set_ylabel(r'surviving fraction $P_\infty$'); ax.legend(loc='upper left')
fs.save(fig, 'ch36_gt_g10interdep', params=dict(N=N, k=k))
from scipy.optimize import minimize_scalar
zc = brentq(lambda z: np.exp(z) - 1 - 2 * z, 0.5, 3); pc = zc / (1 - np.exp(-zc)) ** 2 / k
print('zc', zc, 'pc k', pc * k, 'pc', pc, 'P at pc', theory(pc * 1.0001))
print([(round(p, 3), round(s, 4), round(theory(p), 4), n) for p, s, n in zip(ps[::3], sim[::3], st[::3])])
print('max steps near pc', max(st))
