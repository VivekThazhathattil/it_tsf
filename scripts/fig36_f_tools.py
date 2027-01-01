"""ch36 part F: spring/stress layout minimisation, Gephi-style reading, temporal reachability, higher-order structures."""
import numpy as np, networkx as nx, sys, os
from scipy.optimize import minimize
from scipy.sparse.csgraph import shortest_path
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
from networkx.algorithms.community import louvain_communities
rng = np.random.default_rng(13)
def prep(G):
    nodes = list(G); D = shortest_path(nx.to_scipy_sparse_array(G, nodelist=nodes), unweighted=True); iu = np.triu_indices(len(nodes), 1); return nodes, D, iu
def stress(xflat, D, iu, n):
    X = xflat.reshape(n, 2); diff = X[iu[0]] - X[iu[1]]; r = np.linalg.norm(diff, axis=1) + 1e-12; d = D[iu]; w = d ** -2.0
    E = 0.5 * np.sum(w * (r - d) ** 2); g = (w * (r - d) / r)[:, None] * diff; gr = np.zeros_like(X); np.add.at(gr, iu[0], g); np.add.at(gr, iu[1], -g); return E, gr.ravel()
def run(G, seed):
    nodes, D, iu = prep(G); n = len(nodes); x0 = np.random.default_rng(seed).normal(size=(n, 2)) * 3; tr = [stress(x0.ravel(), D, iu, n)[0]]
    r = minimize(stress, x0.ravel(), args=(D, iu, n), jac=True, method='L-BFGS-B', callback=lambda xk: tr.append(stress(xk, D, iu, n)[0]), options=dict(maxiter=300))
    return nodes, D, iu, x0, r.x.reshape(n, 2), np.array(tr)
Gk = nx.karate_club_graph(); nodes, D, iu, x0, xf, tr = run(Gk, 1); n = len(nodes)
E = lambda X: stress(X.ravel(), D, iu, n)[0]
fr = nx.spring_layout(Gk, seed=1, iterations=500); Xfr = np.array([fr[v] for v in nodes]); 
sc = lambda X: X * (np.sum(np.linalg.norm(X[iu[0]] - X[iu[1]], axis=1) * D[iu] ** -1.0) / np.sum(np.linalg.norm(X[iu[0]] - X[iu[1]], axis=1) ** 2 * 1.0)) if False else X
# best uniform rescaling of FR layout (stress is not scale invariant): minimise over s
ss = np.linspace(0.5, 20, 400); Efr = min(E(s * Xfr) for s in ss); sfr = ss[np.argmin([E(s * Xfr) for s in ss])]
Xsp = np.column_stack([np.linalg.eigh(nx.laplacian_matrix(Gk, nodelist=nodes).toarray().astype(float))[1][:, k] for k in (1, 2)]); Esp = min(E(s * Xsp) for s in np.linspace(1, 60, 600))
print('karate: stress random start %.1f; spectral (best scale) %.1f; Fruchterman-Reingold (best scale %.1f) %.1f; minimised %.2f after %d iterations; sum of weights sum(d^-2 d^2)/2 = %.1f' % (E(x0), Esp, sfr, Efr, tr[-1], len(tr) - 1, 0.5 * len(iu[0])))
Gg = nx.grid_2d_graph(7, 7); Gg = nx.convert_node_labels_to_integers(Gg); ng_, Dg, iug, x0g, xg, trg = run(Gg, 2); print('grid 7x7: stress %.1f -> %.3f in %d iterations' % (trg[0], trg[-1], len(trg) - 1))
mods = louvain_communities(Gk, seed=2); lab = np.zeros(n, int)
for i, m_ in enumerate(mods): lab[list(m_)] = i
print('karate Louvain modules', len(mods), [len(m_) for m_ in mods])
def draw(ax, G, X, c=None, s=None, nodes=None, edge=0.4):
    pos = {v: X[i] for i, v in enumerate(nodes)}; nx.draw_networkx_edges(G, pos, ax=ax, width=edge, edge_color='0.6'); ax.scatter(X[:, 0], X[:, 1], c=c, s=s, edgecolor='k', linewidth=0.4, zorder=3); ax.set_xticks([]); ax.set_yticks([]); ax.set_aspect('equal')
fig, ax = plt.subplots(1, 4, figsize=(9.2, 2.6)); col = np.array(['k', 'r', 'b', 'c', 'm', 'g'])[lab % 6]
draw(ax[0], Gk, x0, c='0.7', s=25, nodes=nodes); ax[0].set_xlabel('random start, $E=%.0f$' % E(x0), fontsize=8)
draw(ax[1], Gk, xf, c='0.7', s=25, nodes=nodes); ax[1].set_xlabel('minimised, $E=%.1f$' % tr[-1], fontsize=8)
draw(ax[2], Gg, xg, c='0.7', s=15, nodes=ng_); ax[2].set_xlabel('$7\\times7$ grid, $E=%.1f$' % trg[-1], fontsize=8)
ax[3].semilogy(tr, 'k-', label='karate club'); ax[3].semilogy(trg, 'r--', label='$7\\times7$ grid'); ax[3].set_xlabel('L-BFGS iteration'); ax[3].set_ylabel('energy $E$'); ax[3].legend(loc='upper right', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch36_layout', params=dict(optimiser='L-BFGS-B'))
# Gephi-style reading: size = betweenness, colour = module; right: same graph with random positions
bt = nx.betweenness_centrality(Gk); bsz = np.array([bt[v] for v in nodes]); 
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.3))
draw(ax[0], Gk, xf, c=col, s=20 + 900 * bsz, nodes=nodes); ax[0].set_xlabel('stress layout', fontsize=8)
draw(ax[1], Gk, rng.normal(size=(n, 2)), c=col, s=20 + 900 * bsz, nodes=nodes); ax[1].set_xlabel('random positions', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch36_gephi_read')
print('top betweenness nodes', sorted(bt, key=bt.get, reverse=True)[:3], 'module sizes', [len(m_) for m_ in mods])
# ---- temporal reachability
Nt = 300; Gs = nx.gnm_random_graph(Nt, 900, seed=7); ed = np.array(Gs.edges()); gc = max(nx.connected_components(Gs), key=len)
print('static aggregated graph: <k>=6, giant component fraction %.3f -> fraction of ordered pairs connected in the static graph %.3f' % (len(gc) / Nt, (len(gc) / Nt) ** 2))
ms = [0.5, 0.75, 1, 1.5, 2, 3, 4, 6, 8]; reach = []; stat = []
for mm in ms:
    cnt = rng.poisson(mm, len(ed)); ev = [(rng.random(), ed[i, 0], ed[i, 1]) for i in range(len(ed)) for _ in range(cnt[i])]; ev.sort()
    Ga = nx.Graph(); Ga.add_nodes_from(range(Nt)); Ga.add_edges_from(ed[cnt > 0]); g_ = max(len(c) for c in nx.connected_components(Ga)) / Nt
    R = np.eye(Nt, dtype=bool)
    for t, u, v in ev: z = R[:, u] | R[:, v]; R[:, u] = z; R[:, v] = z
    reach.append(R.mean()); stat.append(g_ ** 2)
    print('  mean activations per edge %.2f: static aggregate giant fraction %.3f (pairs %.3f) ; time-respecting reachable pairs %.3f' % (mm, g_, g_ ** 2, R.mean()))
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9))
a = ax[0]; P = {'A': (0, 0), 'B': (1, 0.6), 'C': (2, 0)}
for u, v, t in (('A', 'B', 1), ('B', 'C', 2)):
    a.plot(*zip(P[u], P[v]), 'k-', lw=1.2); a.text((P[u][0] + P[v][0]) / 2, (P[u][1] + P[v][1]) / 2 + 0.12 * (1 if u == 'A' else 1), '$t=%d$' % t, ha='center', fontsize=9, color='r')
for k, (x, y) in P.items(): a.scatter([x], [y], s=350, c='w', edgecolor='k', zorder=3); a.text(x, y, k, ha='center', va='center', zorder=4)
a.set_xlim(-0.4, 2.4); a.set_ylim(-0.4, 1.1); a.axis('off'); a.text(1, -0.35, 'A reaches C, C cannot reach A', ha='center', fontsize=8)
ax[1].plot(ms, reach, 'ko-', ms=3); ax[1].plot(ms, stat, 'r--s', ms=3); ax[1].set_xlabel('mean activations per edge'); ax[1].set_ylabel('fraction of pairs reachable'); ax[1].set_xscale('log'); ax[1].set_xticks([0.5, 1, 2, 4, 8]); ax[1].set_xticklabels(['0.5', '1', '2', '4', '8']); ax[1].set_ylim(0, 1)
ax[1].text(0.52, 0.68, 'static aggregate', color='r', fontsize=8); ax[1].text(2.6, 0.38, 'time-respecting', color='k', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch36_temporal', params=dict(N=Nt))
# ---- higher-order: Betti numbers by boundary matrices
def betti(nv, edges, tris, tets=()):
    def bd(lo, hi):
        idx = {s: i for i, s in enumerate(lo)}; B = np.zeros((len(lo), len(hi)))
        for j, s in enumerate(hi):
            for k in range(len(s)): f = s[:k] + s[k + 1:]; B[idx[f], j] = (-1) ** k
        return B
    V = [(i,) for i in range(nv)]; B1 = bd(V, edges); B2 = bd(edges, tris) if tris else np.zeros((len(edges), 0)); B3 = bd(tris, list(tets)) if tets else np.zeros((len(tris), 0))
    rk = lambda B: np.linalg.matrix_rank(B) if B.size else 0
    return nv - rk(B1), len(edges) - rk(B1) - rk(B2), len(tris) - rk(B2) - rk(B3), np.linalg.norm(B1 @ B2) if B2.size else 0
E3 = [(0, 1), (0, 2), (1, 2)]
print('hollow triangle Betti', betti(3, E3, [])[:3], '; filled triangle', betti(3, E3, [(0, 1, 2)])[:3])
E4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]; T4 = [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]
print('tetrahedron surface (4 triangles) Betti', betti(4, E4, T4)[:3], '; solid tetrahedron', betti(4, E4, T4, [(0, 1, 2, 3)])[:3], ' B1B2 norm', betti(4, E4, T4)[3])
fig, ax = plt.subplots(1, 3, figsize=(7.6, 2.4)); tri = np.array([[0, 0], [1, 0], [0.5, 0.85]])
for k, a in enumerate(ax):
    for i, j in ((0, 1), (0, 2), (1, 2)): a.plot(tri[[i, j], 0], tri[[i, j], 1], 'k-', lw=1.2, zorder=2)
    if k == 1: a.fill(tri[:, 0], tri[:, 1], color='c', alpha=0.4, zorder=1)
    if k == 2: a.fill(tri[:, 0], tri[:, 1], color='m', alpha=0.25, zorder=1, hatch='///', edgecolor='m'); a.scatter([0.5], [0.28], c='m', s=15, zorder=4)
    a.scatter(tri[:, 0], tri[:, 1], s=120, c='w', edgecolor='k', zorder=3); a.set_xlim(-0.2, 1.2); a.set_ylim(-0.2, 1.1); a.axis('off')
ax[0].text(0.5, -0.17, 'three pairwise edges', ha='center', fontsize=8); ax[1].text(0.5, -0.17, 'filled 2-simplex', ha='center', fontsize=8); ax[2].text(0.5, -0.17, 'one hyperedge (any order)', ha='center', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch36_higher')
