"""Audit fix: karate graph now unweighted (networkx ships tie-strength weights). S14 figures: (a) NMI versus mixing for three algorithms on a planted-partition benchmark, (b) Markov stability of two karate-club partitions versus time."""
import numpy as np, sys, os, networkx as nx
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
from networkx.algorithms import community as nc
from sklearn.metrics import normalized_mutual_info_score as NMI
rng = np.random.default_rng(2)
ng, sz, kav = 4, 32, 16
truth = np.repeat(range(ng), sz); n = ng*sz
zs = np.arange(2, 11); reps = 12
def lab(P): 
    l = np.zeros(n, int)
    for i, c in enumerate(P):
        for v in c: l[v] = i
    return l
res = {a: np.zeros((len(zs), reps)) for a in ['Louvain', 'label propagation', 'greedy modularity (CNM)']}
for iz, z in enumerate(zs):
    pin = (kav-z)/(sz-1); pout = z/(n-sz)
    for r in range(reps):
        g = nx.planted_partition_graph(ng, sz, pin, pout, seed=int(rng.integers(1e9)))
        res['Louvain'][iz, r] = NMI(truth, lab(nc.louvain_communities(g, seed=r)))
        res['label propagation'][iz, r] = NMI(truth, lab(nc.asyn_lpa_communities(g, seed=r)))
        res['greedy modularity (CNM)'][iz, r] = NMI(truth, lab(nc.greedy_modularity_communities(g)))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
for (name, v), mk, ls in zip(res.items(), 'osd', ['-', '--', '-.']):
    ax[0].errorbar(zs, v.mean(1), yerr=v.std(1), marker=mk, ms=4, ls=ls, capsize=2, label=name)
ax[0].set_xlabel(r'links to other groups $z_{\rm out}$'); ax[0].set_ylabel(r'NMI with planted groups'); ax[0].legend(loc='lower left'); ax[0].text(0.97, 0.97, '(a)', transform=ax[0].transAxes, ha='right', va='top')
K0 = nx.karate_club_graph(); K = nx.Graph(); K.add_nodes_from(K0.nodes(data=True)); K.add_edges_from(K0.edges()); nodes = list(K); A = nx.to_numpy_array(K, nodelist=nodes, weight=None); k = A.sum(1); M = A.sum()/2; pi = k/(2*M); Pm = A/k[:, None]
club = np.array([0 if K.nodes[v]['club'] == 'Mr. Hi' else 1 for v in nodes]); fac = [list(np.where(club == c)[0]) for c in (0, 1)]
best = max((nc.louvain_communities(K, seed=s) for s in range(50)), key=lambda P: nc.modularity(K, P)); b4 = [list(c) for c in best]
def Rt(part, t):
    Pt = np.linalg.matrix_power(Pm, t); return sum((pi[c, None]*Pt[np.ix_(c, c)]).sum()-pi[c].sum()**2 for c in part)
ts = np.arange(1, 11)
ax[1].plot(ts, [Rt(fac, t) for t in ts], 'ko-', ms=4, label='two factions')
ax[1].plot(ts, [Rt(b4, t) for t in ts], 'rs--', ms=4, label='Louvain optimum')
ax[1].set_xlabel(r'number of random-walk steps $t$'); ax[1].set_ylabel(r'Markov stability $R(t)$'); ax[1].legend(loc='upper right'); ax[1].text(0.03, 0.05, '(b)', transform=ax[1].transAxes)
fs.save(fig, 'ch36_gt_comm', source_data=['networkx karate_club_graph (edge weights dropped; audit fix)', 'planted_partition_graph (generated)'], params=dict(groups=ng, size=sz, mean_degree=kav, reps=reps))
print({a: np.round(v.mean(1), 2).tolist() for a, v in res.items()})
