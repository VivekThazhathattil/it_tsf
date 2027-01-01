"""GT2: bridges, articulation points and the block-cut tree of a 10-node graph."""
import sys, os, numpy as np, networkx as nx
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle
from figstyle import plt
B = nx.Graph([(0,1),(1,2),(2,0),(2,3),(3,4),(4,5),(5,3),(5,6),(6,7),(7,8),(8,6),(1,9)])
pos = {0:(0,0),1:(1,0.9),2:(1,-0.9),9:(1.7,1.6),3:(2.2,-0.9),4:(2.8,-1.7),5:(3.4,-0.5),6:(4.5,-0.5),7:(5.1,0.3),8:(5.1,-1.3)}
br = set(map(frozenset, nx.bridges(B))); art = set(nx.articulation_points(B)); blocks = [sorted(b) for b in nx.biconnected_components(B)]
print('bridges', sorted(map(sorted, br)), 'art', sorted(art), 'blocks', blocks)
fig, ax = plt.subplots(2, 1, figsize=(5.6, 3.6), gridspec_kw=dict(height_ratios=[2.2, 0.7]))
a = ax[0]
nx.draw_networkx_edges(B, pos, ax=a, edgelist=[e for e in B.edges() if frozenset(e) not in br], edge_color='b', width=1.5)
nx.draw_networkx_edges(B, pos, ax=a, edgelist=[e for e in B.edges() if frozenset(e) in br], edge_color='r', width=2.2, style='--')
nx.draw_networkx_nodes(B, pos, ax=a, nodelist=[v for v in B if v not in art], node_color='w', edgecolors='k', node_size=150, node_shape='o')
nx.draw_networkx_nodes(B, pos, ax=a, nodelist=sorted(art), node_color='k', edgecolors='k', node_size=150, node_shape='s')
nx.draw_networkx_labels(B, pos, ax=a, font_size=8, font_color='k', labels={v: str(v) for v in B if v not in art})
nx.draw_networkx_labels(B, pos, ax=a, font_size=8, font_color='w', labels={v: str(v) for v in art})
a.text(2.5, -2.3, '(a)', ha='center'); a.axis('off'); a.set_xlim(-0.4, 5.5); a.set_ylim(-2.4, 1.9)
chain = [('B', [1, 9]), ('c', 1), ('B', [0, 1, 2]), ('c', 2), ('B', [2, 3]), ('c', 3), ('B', [3, 4, 5]), ('c', 5), ('B', [5, 6]), ('c', 6), ('B', [6, 7, 8])]
assert sorted(sorted(x[1]) for x in chain if x[0] == 'B') == sorted(blocks) and sorted(x[1] for x in chain if x[0] == 'c') == sorted(art)
b_ = ax[1]
for i, (k, v) in enumerate(chain):
    x = i
    if i: b_.plot([i - 1, i], [0, 0], 'k-', lw=1, zorder=1)
    if k == 'B': b_.text(x, 0, ''.join(map(str, v)), ha='center', va='center', fontsize=7.5, bbox=dict(boxstyle='round,pad=0.25', fc='w', ec='b'), zorder=2)
    else: b_.text(x, 0, str(v), ha='center', va='center', fontsize=8, color='w', bbox=dict(boxstyle='square,pad=0.25', fc='k', ec='k'), zorder=2)
b_.text(5, -0.9, '(b)', ha='center'); b_.set_xlim(-0.6, 10.6); b_.set_ylim(-1.1, 0.5); b_.axis('off')
figstyle.save(fig, 'ch35_gt_blocks', source_data=['hand-built 10-node graph'], params={})
