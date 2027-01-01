"""Giant-component fraction of a random geometric graph (unit torus) versus an Erdos-Renyi graph at equal mean degree."""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
import numpy as np, networkx as nx, figstyle as fs, matplotlib.pyplot as plt
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
n = 4000; degs = np.linspace(1, 9, 33); res = {'rgg': [], 'er': [], 'rgg_conn': []}
def gcc(rows, cols):
    A = coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n)); nc, lab = connected_components(A, directed=False); return np.bincount(lab).max() / n
for d in degs:
    g1 = []; g2 = []
    for s in range(6):
        r = np.random.default_rng(100 * s + int(d * 10)); P = r.random((n, 2)); rad = np.sqrt(d / (np.pi * n))
        pairs = cKDTree(P, boxsize=1.0).query_pairs(rad, output_type='ndarray'); g1.append(gcc(pairs[:, 0], pairs[:, 1]) if len(pairs) else 1 / n)
        g = nx.fast_gnp_random_graph(n, d / (n - 1), seed=s); e = np.array(g.edges()); g2.append(gcc(e[:, 0], e[:, 1]) if len(e) else 1 / n)
    res['rgg'].append(np.mean(g1)); res['er'].append(np.mean(g2))
fig, ax = plt.subplots()
ax.plot(degs, res['er'], 'b--', label='Erd\\H{o}s--R\\\'enyi'.replace('\\H{o}', 'ö').replace("\\'e", 'é'))
ax.plot(degs, res['rgg'], 'k-o', ms=3, label='random geometric graph (torus)')
ax.axvline(1, color='b', ls=':', lw=0.8); ax.axvline(4.51, color='k', ls=':', lw=0.8)
ax.set_xlabel(r'mean degree $\langle k\rangle$'); ax.set_ylabel('giant component fraction'); ax.legend(loc='lower right')
fs.save(fig, 'ch36_gt_g10rgg', params=dict(n=n, reps=6))
print([(round(d, 2), round(a, 3), round(b, 3)) for d, a, b in zip(degs[::4], res['rgg'][::4], res['er'][::4])])
