"""GT2: balanced bisection of a geometric graph: exact optimum (brute force), spectral (Fiedler), Kernighan-Lin."""
import sys, os, itertools, numpy as np, networkx as nx
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle
from figstyle import plt
n = 24
G = nx.random_geometric_graph(n, 0.33, seed=7)
while not nx.is_connected(G):
    raise SystemExit('not connected')
pos = nx.get_node_attributes(G, 'pos'); E = np.array(G.edges())
def cut(mask): return int(np.sum(mask[E[:, 0]] != mask[E[:, 1]]))
best = (10**9, None); cnt = 0
combs = np.array(list(itertools.combinations(range(1, n), n // 2 - 1)))  # node 0 fixed in side A
cuts = np.empty(len(combs), int)
for i, c in enumerate(combs):
    m = np.zeros(n, bool); m[c] = True; m[0] = True; cuts[i] = cut(m)
imin = cuts.argmin(); mo = np.zeros(n, bool); mo[combs[imin]] = True; mo[0] = True
nopt = int((cuts == cuts.min()).sum())
L = nx.laplacian_matrix(G, nodelist=range(n)).toarray().astype(float); w, V = np.linalg.eigh(L); f = V[:, 1]
ms = np.zeros(n, bool); ms[np.argsort(f)[n // 2:]] = True
A, B = nx.community.kernighan_lin_bisection(G, seed=3); mk = np.zeros(n, bool); mk[list(B)] = True
rng = np.random.default_rng(0); rc = [cut(np.isin(np.arange(n), rng.permutation(n)[:n // 2])) for _ in range(2000)]
print('n', n, 'm', G.number_of_edges(), 'subsets', len(combs), 'opt cut', cuts.min(), 'num optimal (halves)', nopt, 'spectral', cut(ms), 'KL', cut(mk),
      'random mean', np.mean(rc), 'lambda2', w[1], 'lower bound lambda2 n/4', w[1] * n / 4)
fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.6))
for a, m, lab in zip(ax, [mo, ms, mk], ['exact', 'spectral', 'Kernighan--Lin']):
    nx.draw_networkx_edges(G, pos, ax=a, edge_color='0.6', width=0.8)
    cutE = [(u, v) for u, v in G.edges() if m[u] != m[v]]
    nx.draw_networkx_edges(G, pos, edgelist=cutE, ax=a, edge_color='r', style='--', width=1.4)
    nx.draw_networkx_nodes(G, pos, ax=a, node_color=['b' if x else 'w' for x in m], edgecolors='k', node_size=60)
    a.set_title(''); a.text(0.5, -0.07, f'({"abc"[[mo is m, ms is m, mk is m].index(True)]}) {lab}: cut $={cut(m)}$', transform=a.transAxes, ha='center', va='top')
    a.set_xlim(-0.05, 1.05); a.set_ylim(-0.05, 1.05); a.axis('off')
figstyle.save(fig, 'ch35_gt_partition', source_data=['random_geometric_graph(24,0.33,seed=7), brute force over all bisections'], params=dict(n=n, r=0.33))
