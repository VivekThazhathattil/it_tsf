"""ch36 part B: centralities on Zachary karate club and toy graphs; PageRank convergence; Katz limit; HITS."""
import numpy as np, networkx as nx, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
np.set_printoptions(precision=4, suppress=True, linewidth=150)
rng = np.random.default_rng(7)
# toy graph: triangles {1,2,3},{5,6,7}; node 4 bridges 3 and 5; node 8 pendant on 1
T = nx.Graph([(1, 2), (1, 3), (2, 3), (3, 4), (4, 5), (5, 6), (5, 7), (6, 7), (1, 8)])
nodes = sorted(T); A = nx.to_numpy_array(T, nodelist=nodes); lam, V = np.linalg.eigh(A); v1 = np.abs(V[:, -1]); v1 /= v1.sum()
print('toy lambda1=%.4f' % lam[-1])
cl = nx.closeness_centrality(T); bt = nx.betweenness_centrality(T, normalized=False); pr = nx.pagerank(T, alpha=0.85, tol=1e-14)
K = lambda a: np.linalg.solve(np.eye(8) - a * A, A @ np.ones(8))*a  # sum_{k>=1} a^k A^k 1
for a in (0.02, 0.2, 0.41): print('Katz alpha=%.2f' % a, K(a) / K(a).sum())
print('node deg closeness betweenness eigenvec(sum1) pagerank')
for i, n in enumerate(nodes): print(n, T.degree(n), '%.3f %.2f %.3f %.3f' % (cl[n], bt[n], v1[i], pr[n]))
print('sum dist from node 3:', sum(nx.single_source_shortest_path_length(T, 3).values()), ' node 4:', sum(nx.single_source_shortest_path_length(T, 4).values()))
# karate club
G = nx.karate_club_graph(); pos = nx.spring_layout(G, seed=3, iterations=300)
meas = {'degree': nx.degree_centrality(G), 'closeness': nx.closeness_centrality(G), 'betweenness': nx.betweenness_centrality(G), 'eigenvector': nx.eigenvector_centrality(G, max_iter=1000)}
for k, v in meas.items(): print('karate', k, 'top3', sorted(v, key=v.get, reverse=True)[:3], [round(v[i], 3) for i in sorted(v, key=v.get, reverse=True)[:3]])
fig, axs = plt.subplots(1, 4, figsize=(8.4, 2.4))
for ax, (k, v) in zip(axs, meas.items()):
    val = np.array([v[i] for i in G]); nx.draw_networkx_edges(G, pos, ax=ax, width=0.4, edge_color='0.6')
    sc = ax.scatter([pos[i][0] for i in G], [pos[i][1] for i in G], c=val, cmap='viridis', s=40, edgecolor='k', linewidth=0.4, zorder=3)
    cb = fig.colorbar(sc, ax=ax, fraction=0.05, pad=0.01); cb.ax.tick_params(labelsize=6); ax.set_xlabel(k, fontsize=9); ax.set_xticks([]); ax.set_yticks([])
fig.tight_layout(); fs.save(fig, 'ch36_karate_centrality')
print('karate rank corr degree-eig:', np.corrcoef([meas['degree'][i] for i in G], [meas['eigenvector'][i] for i in G])[0, 1], ' degree-betw', np.corrcoef([meas['degree'][i] for i in G], [meas['betweenness'][i] for i in G])[0, 1])
# PageRank power iteration on a directed scale-free graph
D = nx.DiGraph(nx.scale_free_graph(400, seed=2)); D.remove_edges_from(nx.selfloop_edges(D)); n = 400
Ad = nx.to_numpy_array(D, nodelist=range(n)); outd = Ad.sum(1); P = np.where(outd[:, None] > 0, Ad / np.maximum(outd, 1)[:, None], 1.0 / n)
print('dangling nodes', int((outd == 0).sum()), 'second eigenvalue modulus of P:', np.sort(np.abs(np.linalg.eigvals(P)))[-2])
def pr_iter(alpha, nit=80):
    x = np.ones(n) / n; res = []; 
    for _ in range(nit):
        xn = alpha * x @ P + (1 - alpha) / n; res.append(np.abs(xn - x).sum()); x = xn
    return np.array(res), x
fig, ax0 = plt.subplots(figsize=(5.2, 3.3)); ax = [ax0, None]
for a, c in ((0.5, 'k'), (0.85, 'r'), (0.99, 'b')):
    r, x = pr_iter(a, 80); ax[0].semilogy(np.arange(1, len(r) + 1), r, c + '-', label='$\\alpha=%.2f$' % a)
    ax[0].semilogy(np.arange(1, len(r) + 1), r[0] * a ** np.arange(len(r)), c + ':')
    print('PR alpha=%.2f iterations to residual<1e-8: %d' % (a, int(np.argmax(r < 1e-8)) + 1 if (r < 1e-8).any() else -1), ' ln(1e-8)/ln(alpha)=%.0f' % (np.log(1e-8) / np.log(a)))
ax[0].set_xlabel('iteration $t$'); ax[0].set_ylabel('$\\|x_{t+1}-x_t\\|_1$'); ax[0].legend(loc='upper right'); ax[0].set_ylim(1e-12, 1); ax[0].set_xlim(0, 80)
fig.tight_layout(); fs.save(fig, 'ch36_pagerank')
# Katz -> eigenvector
fig, ax1 = plt.subplots(figsize=(5.2, 3.3)); ax = [None, ax1]
G2 = nx.barabasi_albert_graph(300, 2, seed=1); A2 = nx.to_numpy_array(G2); l2, V2 = np.linalg.eigh(A2); e1 = np.abs(V2[:, -1]); e1 /= e1.sum(); dd = A2.sum(1); dd = dd / dd.sum()
fr = np.linspace(0.01, 0.999, 60); dist = []
for f in fr:
    al = f / l2[-1]; kz = al * np.linalg.solve(np.eye(300) - al * A2, A2 @ np.ones(300)); kz /= kz.sum(); dist.append(0.5 * np.abs(kz - e1).sum())
d0 = 0.5 * np.abs(dd - e1).sum(); print('Katz: TV distance to eigenvector centrality at alpha*lam1=0.01: %.3f, 0.5: %.3f, 0.99: %.3f, 0.999: %.3f; degree-vs-eigvec distance %.3f' % (dist[0], np.interp(0.5, fr, dist), np.interp(0.99, fr, dist), dist[-1], d0))
ax[1].plot(fr, dist, 'k-', label='Katz vs eigenvector'); ax[1].axhline(d0, color='r', ls='--', label='degree vs eigenvector')
ax[1].set_xlabel('$\\alpha\\lambda_1$'); ax[1].set_ylabel('total-variation distance'); ax[1].legend(loc='center left')
fig.tight_layout(); fs.save(fig, 'ch36_katz')
# HITS toy
H = nx.DiGraph([(1, 3), (1, 4), (2, 3), (2, 4), (2, 5), (3, 5), (6, 3), (6, 5), (4, 5)]); Ah = nx.to_numpy_array(H, nodelist=sorted(H))
u, s, vt = np.linalg.svd(Ah); h = np.abs(u[:, 0]); a = np.abs(vt[0]); print('HITS sigma1^2=%.4f' % s[0] ** 2, '\n hubs', h / h.max(), '\n auth', a / a.max())
hh, aa = nx.hits(H, max_iter=1000, tol=1e-12, normalized=True); print(' nx hubs', {k: round(v, 3) for k, v in hh.items()}, ' auth', {k: round(v, 3) for k, v in aa.items()})
print('pagerank H', {k: round(v, 3) for k, v in nx.pagerank(H).items()})
