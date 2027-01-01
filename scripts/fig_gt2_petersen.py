"""GT2: Petersen graph. (a) a subdivision of K33 (red) found by the planarity test; (b) the five spokes contracted give K5."""
import sys, os, numpy as np, networkx as nx
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle
from figstyle import plt
P = nx.petersen_graph()
pos = {i: (np.cos(np.pi / 2 + 2 * np.pi * i / 5), np.sin(np.pi / 2 + 2 * np.pi * i / 5)) for i in range(5)}
pos.update({5 + i: (0.5 * np.cos(np.pi / 2 + 2 * np.pi * i / 5), 0.5 * np.sin(np.pi / 2 + 2 * np.pi * i / 5)) for i in range(5)})
ok, cert = nx.check_planarity(P, counterexample=True)
branch = [v for v in cert if cert.degree(v) == 3]; removed = [v for v in P if v not in cert][0]
S = nx.Graph(cert)
print('planar', ok, 'cert nodes', cert.number_of_nodes(), 'edges', cert.number_of_edges(), 'branch', branch, 'removed', removed)
fig, ax = plt.subplots(1, 2, figsize=(6.6, 3.1))
a = ax[0]
nx.draw_networkx_edges(P, pos, ax=a, edge_color='0.7', width=0.9, style='--')
nx.draw_networkx_edges(P, pos, edgelist=list(cert.edges()), ax=a, edge_color='r', width=1.8)
nx.draw_networkx_nodes(P, pos, nodelist=[v for v in P if v not in branch], ax=a, node_color='w', edgecolors='k', node_size=70)
nx.draw_networkx_nodes(P, pos, nodelist=branch, ax=a, node_color='b', edgecolors='k', node_size=90)
a.text(0, -1.5, '(a)', ha='center', fontsize=10)
b = ax[1]
spokes = [(i, i + 5) for i in range(5)]
nx.draw_networkx_edges(P, pos, ax=b, edgelist=[e for e in P.edges() if e not in spokes and (e[1], e[0]) not in spokes], edge_color='k', width=1.0)
nx.draw_networkx_edges(P, pos, ax=b, edgelist=spokes, edge_color='c', width=3.0)
nx.draw_networkx_nodes(P, pos, ax=b, node_color='w', edgecolors='k', node_size=70)
b.text(0, -1.5, '(b)', ha='center', fontsize=10)
for a_ in ax: a_.set_xlim(-1.25, 1.25); a_.set_ylim(-1.6, 1.25); a_.set_aspect('equal'); a_.axis('off')
figstyle.save(fig, 'ch35_gt_petersen', source_data=['networkx petersen_graph, check_planarity(counterexample=True)'], params={})
