"""ch35 figures A: graph basics, spectra, Cheeger, random walks, PageRank, pipe network, effective resistance."""
import sys, os, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, networkx as nx, scipy.linalg as sl, scipy.sparse as sp
import figstyle as fs
import matplotlib.pyplot as plt
np.set_printoptions(precision=4, suppress=True, linewidth=150)
rng = np.random.default_rng(35)
E6 = [(0,1),(0,2),(1,2),(1,3),(2,4),(3,4),(3,5),(4,5)]
POS6 = {0:(0,1),1:(1,2),2:(1,0),3:(2.6,2),4:(2.6,0),5:(3.6,1)}
def G6():
    G = nx.Graph(); G.add_nodes_from(range(6)); G.add_edges_from(E6); return G
def draw(G, pos, ax, nc='w', ec='k', lw=1.2, labels=True, ns=380, edge_colors='k', widths=1.2, style='-', font=9):
    nx.draw_networkx_edges(G, pos, ax=ax, edge_color=edge_colors, width=widths, style=style)
    nx.draw_networkx_nodes(G, pos, ax=ax, node_color=nc, edgecolors=ec, linewidths=lw, node_size=ns)
    if labels: nx.draw_networkx_labels(G, pos, ax=ax, font_size=font)
    ax.set_aspect('equal'); ax.axis('off')

# ---- Q1 pipe network graph + adjacency
G = G6(); A = nx.to_numpy_array(G, nodelist=range(6)); print('A=\n', A); d = A.sum(1); print('deg', d, 'sum', d.sum(), '2m', 2*len(E6))
B = np.zeros((6, 8))
for k, (i, j) in enumerate(E6): B[i, k] = 1; B[j, k] = -1
L = np.diag(d) - A; print('B B^T == L', np.allclose(B @ B.T, L)); print('B=\n', B)
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0), gridspec_kw=dict(width_ratios=[1.25, 1]))
draw(G, POS6, ax[0], nc='lightgray')
for k, (i, j) in enumerate(E6):
    x = (np.array(POS6[i]) + np.array(POS6[j])) / 2; ax[0].text(x[0] + 0.05, x[1] + 0.12, 'e%d' % (k+1), fontsize=7, color='r')
ax[1].imshow(A, cmap='Greys', vmin=0, vmax=1.6)
for i in range(6):
    for j in range(6): ax[1].text(j, i, int(A[i, j]), ha='center', va='center', color='w' if A[i, j] else 'k', fontsize=9)
ax[1].set_xticks(range(6)); ax[1].set_yticks(range(6)); ax[1].set_xlabel('column $j$'); ax[1].set_ylabel('row $i$')
ax[0].text(-0.05, 1.0, '(a)', transform=ax[0].transAxes); ax[1].text(-0.2, 1.0, '(b)', transform=ax[1].transAxes)
fig.tight_layout(); fs.save(fig, 'ch35_pipenet', params=dict(edges=E6))

# ---- Q2 walks
lam = np.linalg.eigvalsh(A); print('adj eig', lam)
ks = np.arange(0, 13); tot = []; w05 = []
Ak = np.eye(6)
for k in ks: tot.append(Ak.sum()); w05.append(Ak[0, 5]); Ak = Ak @ A
tot = np.array(tot); w05 = np.array(w05); print('total walks', tot); print('W05', w05); print('A2', np.linalg.matrix_power(A, 2)); print('A3[0,5]', np.linalg.matrix_power(A, 3)[0, 5])
print('ratio', tot[1:] / tot[:-1], 'lam1', lam[-1]); print('dist 0-5', nx.shortest_path_length(G, 0, 5), 'diam', nx.diameter(G))
print('trace A3/6 triangles', np.trace(np.linalg.matrix_power(A, 3)) / 6)
fig, ax = plt.subplots(figsize=(5.0, 3.2))
ax.semilogy(ks, tot, 'ko-', ms=4, label='all walks $\\mathbf{1}^{T}A^k\\mathbf{1}$')
m = w05 > 0
ax.semilogy(ks[m], w05[m], 'rs--', ms=4, label='walks from node 0 to node 5, $(A^k)_{05}$')
ax.semilogy(ks, tot[6] / lam[-1]**6 * lam[-1]**ks, 'b:', label='$\\mathrm{const}\\times\\lambda_1^{\\,k}$')
ax.set_xlabel('walk length $k$'); ax.set_ylabel('number of walks'); ax.legend(loc='upper left'); fig.tight_layout()
fs.save(fig, 'ch35_walks', params=dict(lam1=lam[-1]))

# ---- Q3 spanning trees
Lm = np.diag(d) - A; nst = round(np.linalg.det(Lm[1:, 1:])); print('spanning trees', nst)
cnt = 0
for sub in itertools.combinations(range(8), 5):
    H = nx.Graph(); H.add_nodes_from(range(6)); H.add_edges_from([E6[i] for i in sub])
    cnt += nx.is_connected(H)
print('brute count', cnt)
for n in [4, 5, 6]:
    K = np.ones((n, n)) - np.eye(n); Ln = np.diag(K.sum(1)) - K; print('K%d trees' % n, round(np.linalg.det(Ln[1:, 1:])), n**(n-2))
T = nx.minimum_spanning_tree(G); tedges = list(T.edges()); print('tree edges', tedges)
cyc = []
for (i, j) in E6:
    if (i, j) not in tedges and (j, i) not in tedges:
        P = nx.shortest_path(T, i, j); cyc.append(P); print('fundamental cycle', P + [i])
fig, ax = plt.subplots(figsize=(4.6, 2.9))
ec = ['b' if (i, j) in tedges or (j, i) in tedges else 'r' for (i, j) in E6]
wd = [2.6 if c == 'b' else 1.4 for c in ec]; stl = ['-' if c == 'b' else '--' for c in ec]
nx.draw_networkx_edges(G, POS6, ax=ax, edgelist=E6, edge_color=ec, width=wd, style=stl)
nx.draw_networkx_nodes(G, POS6, ax=ax, node_color='lightgray', edgecolors='k', node_size=380); nx.draw_networkx_labels(G, POS6, ax=ax, font_size=9)
ax.set_aspect('equal'); ax.axis('off'); fig.tight_layout(); fs.save(fig, 'ch35_trees', params=dict(tree=tedges))

# ---- Q4 Delaunay planarity, cospectral, isomorphism
from scipy.spatial import Delaunay
print('K5 planar', nx.check_planarity(nx.complete_graph(5))[0], 'K33 planar', nx.check_planarity(nx.complete_bipartite_graph(3, 3))[0])
S1 = nx.star_graph(4); S2 = nx.disjoint_union(nx.cycle_graph(4), nx.empty_graph(1))
print('cospectral', np.linalg.eigvalsh(nx.to_numpy_array(S1)), np.linalg.eigvalsh(nx.to_numpy_array(S2)), 'iso', nx.is_isomorphic(S1, S2))
from networkx.generators.atlas import graph_atlas_g
print('graphs on 4 nodes', sum(1 for g in graph_atlas_g() if g.number_of_nodes() == 4), 'labelled', 2**6)
ns = np.array([10, 20, 50, 100, 200, 500, 1000, 2000, 5000]); Es = []; hull = []
for n in ns:
    P = rng.random((n, 2)); tri = Delaunay(P); ed = set()
    for s in tri.simplices:
        for a, b in ((0, 1), (1, 2), (0, 2)): ed.add(tuple(sorted((s[a], s[b]))))
    Es.append(len(ed)); hull.append(len(tri.convex_hull))
Es = np.array(Es); hull = np.array(hull); print('V', ns, 'E', Es, 'hull', hull, '3V-3-h', 3*ns-3-hull)
P = rng.random((40, 2)); tri = Delaunay(P)
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.1))
ax[0].triplot(P[:, 0], P[:, 1], tri.simplices, color='k', lw=0.7); ax[0].plot(P[:, 0], P[:, 1], 'ro', ms=3)
ax[0].set_aspect('equal'); ax[0].set_xlabel('$x$'); ax[0].set_ylabel('$y$')
ax[1].loglog(ns, Es, 'ko', label='edges of Delaunay mesh, $E$'); ax[1].loglog(ns, 3*ns - 6, 'r--', label='planar bound $3V-6$'); ax[1].loglog(ns, ns*(ns-1)/2, 'b:', label='complete graph $V(V-1)/2$')
ax[1].set_xlabel('number of vertices $V$'); ax[1].set_ylabel('number of edges $E$'); ax[1].legend(loc='upper left', fontsize=8)
ax[0].text(-0.2, 1.0, '(a)', transform=ax[0].transAxes); ax[1].text(-0.2, 1.0, '(b)', transform=ax[1].transAxes)
fig.tight_layout(); fs.save(fig, 'ch35_planar')

# ---- Q5 adjacency spectrum
K = nx.karate_club_graph(); Ak = nx.to_numpy_array(K, weight=None); lk, vk = np.linalg.eigh(Ak); dk = Ak.sum(1)
print('karate n', len(Ak), 'm', K.number_of_edges(), 'avg deg', dk.mean(), 'dmax', dk.max(), 'lam1', lk[-1], 'sqrt dmax', np.sqrt(dk.max()))
v1 = np.abs(vk[:, -1]); print('top eigvec centrality nodes', np.argsort(-v1)[:4], 'top degree', np.argsort(-dk)[:4])
gr = nx.grid_2d_graph(4, 4); lg = np.linalg.eigvalsh(nx.to_numpy_array(gr)); print('grid spectrum', lg, 'bip', nx.is_bipartite(gr))
fig, ax = plt.subplots(1, 3, figsize=(8.4, 2.9))
ax[0].plot(np.arange(1, 17), lg, 'ko', ms=4, label='$4\\times4$ grid (bipartite)'); l6 = np.linalg.eigvalsh(A)
ax[0].plot(np.arange(1, 7), l6, 'rs', ms=4, label='network of \\cref{ch35:fig-pipenet}'.replace('\\cref{ch35:fig-pipenet}', 'pipe graph (has triangles)'))
ax[0].axhline(0, color='gray', lw=0.5); ax[0].set_xlabel('index $i$ (sorted)'); ax[0].set_ylabel('eigenvalue $\\lambda_i(A)$'); ax[0].set_ylim(-3.6, 6.0); ax[0].legend(fontsize=7, loc='upper left')
ax[1].scatter(dk, v1 / v1.max(), c='b', s=18); ax[1].set_xlabel('degree $d_i$'); ax[1].set_ylabel('centrality $v_{1,i}/v_{1,\\max}$')
posk = nx.spring_layout(K, seed=3); nx.draw_networkx_edges(K, posk, ax=ax[2], width=0.5)
nx.draw_networkx_nodes(K, posk, ax=ax[2], node_size=30 + 300 * v1 / v1.max(), node_color=v1, cmap='Greys', edgecolors='k', linewidths=0.5); ax[2].axis('off')
for a, t in zip(ax, '(a)(b)(c)'.replace(')(', ')|(').split('|')): a.text(-0.05 if a is ax[2] else -0.2, 1.0, t, transform=a.transAxes)
fig.tight_layout(); fs.save(fig, 'ch35_adjspec')

# ---- Q6 Laplacian of path
n = 12; Pp = nx.path_graph(n); Lp = nx.laplacian_matrix(Pp).toarray().astype(float); w, V = np.linalg.eigh(Lp)
kk = np.arange(n); ana = 2 - 2*np.cos(np.pi*kk/n); print('path eig err', abs(w - ana).max())
jj = np.arange(n); chk = max(abs(abs(V[:, k]) - abs(np.cos(np.pi*k*(jj+0.5)/n)) / np.linalg.norm(np.cos(np.pi*k*(jj+0.5)/n))).max() for k in range(n)); print('eigvec err', chk)
x = np.array([0, 1, 3, 2, 2, 5, 4, 4, 1, 0, 0, 2.]); print('x^T L x', x @ Lp @ x, 'sum sq diff', np.sum(np.diff(x)**2))
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0))
ax[0].plot(kk, w, 'ko', ms=5, label='numerical'); kc = np.linspace(0, n-1, 200); ax[0].plot(kc, 2-2*np.cos(np.pi*kc/n), 'r--', label='$2-2\\cos(\\pi k/n)$')
ax[0].plot(kc, (np.pi*kc/n)**2, 'b:', label='$(\\pi k/n)^2$'); ax[0].set_xlabel('mode number $k$'); ax[0].set_ylabel('Laplacian eigenvalue $\\lambda_k$'); ax[0].legend(fontsize=8)
for k, ls in zip(range(1, 5), fs.LS): ax[1].plot(jj, V[:, k] * np.sign(V[0, k]), marker='o', ms=3, ls=ls, label='$k=%d$' % k)
ax[1].set_xlabel('node index $j$'); ax[1].set_ylabel('eigenvector component'); ax[1].set_ylim(-0.5, 0.68); ax[1].legend(fontsize=8, ncol=4, loc='upper center', columnspacing=0.8, handlelength=1.6)
fig.tight_layout(); fs.save(fig, 'ch35_laplacepath')

# ---- Q7 algebraic connectivity
def lam2(G): return np.sort(np.linalg.eigvalsh(nx.laplacian_matrix(G).toarray().astype(float)))[1]
nn = np.array([4, 6, 9, 16, 25, 36, 49, 64, 100])
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0))
rows = {}
for nm, f, ls in [('path', lambda n: nx.path_graph(n), 'k-o'), ('cycle', lambda n: nx.cycle_graph(n), 'r--s'), ('square grid $\\sqrt{n}\\times\\sqrt{n}$', lambda n: nx.grid_2d_graph(int(round(n**.5)), int(round(n**.5))), 'b-.^'), ('complete', lambda n: nx.complete_graph(n), 'g:d')]:
    vals = [lam2(f(n)) for n in nn]; rows[nm] = vals; ax[0].loglog(nn, vals, ls, ms=4, label=nm)
print('lam2 table n', nn); [print(k, np.round(v, 4)) for k, v in rows.items()]
ax[0].set_xlabel('number of nodes $n$'); ax[0].set_ylabel('algebraic connectivity $\\lambda_2$'); ax[0].legend(fontsize=7)
Kc = nx.complete_graph(10); D = nx.disjoint_union(Kc, Kc); D.add_edge(0, 10); Ld = nx.laplacian_matrix(D).toarray().astype(float); wd_, Vd = np.linalg.eigh(Ld)
print('dumbbell lam2', wd_[1], 'lam3', wd_[2], 'n', 20)
fv = Vd[:, 1]; ax[1].plot(range(20), fv, 'ko', ms=5); ax[1].axhline(0, color='gray', lw=0.5); ax[1].axvline(9.5, color='r', ls='--', lw=0.8)
ax[1].set_xlabel('node index (two $K_{10}$ + one edge)'); ax[1].set_ylabel('Fiedler vector component')
fig.tight_layout(); fs.save(fig, 'ch35_lambda2')

# ---- Q8 Cheeger
def cond_all(G):
    Aa = nx.to_numpy_array(G); n = len(Aa); dd = Aa.sum(1); vol = dd.sum(); best = 1e9
    for mask in range(1, 2**(n-1)):
        s = np.array([(mask >> i) & 1 for i in range(n)], bool)
        if s.all(): continue
        cut = Aa[np.ix_(s, ~s)].sum(); v = min(dd[s].sum(), dd[~s].sum())
        if v > 0: best = min(best, cut / v)
    return best
def lam2n_sweep(G):
    Aa = nx.to_numpy_array(G); dd = Aa.sum(1); Ls = np.eye(len(Aa)) - Aa / np.sqrt(np.outer(dd, dd)); w, V = np.linalg.eigh(Ls)
    f = V[:, 1] / np.sqrt(dd); order = np.argsort(f); best = 1e9; vol = dd.sum()
    for t in range(1, len(Aa)):
        s = np.zeros(len(Aa), bool); s[order[:t]] = True; cut = Aa[np.ix_(s, ~s)].sum(); best = min(best, cut / min(dd[s].sum(), dd[~s].sum()))
    return w[1], best
res = []; tests = []
for p in [0.2, 0.25, 0.3, 0.4, 0.5, 0.7]:
    for _ in range(25):
        g = nx.gnp_random_graph(13, p, seed=int(rng.integers(1e9)))
        if nx.is_connected(g): tests.append(('er', g))
for n_ in [6, 8, 10, 12, 14]: tests += [('path', nx.path_graph(n_)), ('cycle', nx.cycle_graph(n_)), ('complete', nx.complete_graph(n_))]
for a, b in [(3, 4), (4, 4), (2, 6), (3, 3)]: tests.append(('grid', nx.convert_node_labels_to_integers(nx.grid_2d_graph(a, b))))
for k in [4, 5, 6, 7]:
    g = nx.disjoint_union(nx.complete_graph(k), nx.complete_graph(k)); g.add_edge(0, k); tests.append(('dumbbell', g))
for tag, g in tests:
    l2, hs = lam2n_sweep(g); h = cond_all(g); res.append((tag, l2, h, hs))
viol = sum(1 for _, l2, h, hs in res if not (l2/2 - 1e-9 <= h <= np.sqrt(2*l2) + 1e-9)); print('Cheeger tests', len(res), 'violations', viol)
print('max h/sqrt(2 lam2)', max(h/np.sqrt(2*l2) for _, l2, h, _ in res), 'min h/(lam2/2)', min(h/(l2/2) for _, l2, h, _ in res), 'max sweep/sqrt(2lam2)', max(hs/np.sqrt(2*l2) for _, l2, _, hs in res), 'sweep<=h*?', max(hs/h for _, _, h, hs in res))
Kc8 = nx.complete_graph(8); print('K8', lam2n_sweep(Kc8), cond_all(Kc8))
fig, ax = plt.subplots(figsize=(5.0, 3.5)); xx = np.logspace(-2.3, 0.35, 200)
ax.loglog(xx, xx/2, 'b--', label='lower bound $\\lambda_2/2$'); ax.loglog(xx, np.sqrt(2*xx), 'r--', label='upper bound $\\sqrt{2\\lambda_2}$')
mk = dict(er='ko', path='c^', cycle='ms', complete='gd', grid='bv', dumbbell='r*')
for tag in mk: 
    pts = [(l2, h) for t, l2, h, _ in res if t == tag]; ax.loglog(*zip(*pts), mk[tag], ms=4, mfc='none' if tag != 'dumbbell' else 'r', label=tag)
ax.set_xlabel('$\\lambda_2$ of the normalised Laplacian'); ax.set_ylabel('conductance $h(G)$'); ax.legend(fontsize=7, loc='lower right', ncol=2); fig.tight_layout()
fs.save(fig, 'ch35_cheeger', params=dict(ntests=len(res)))

# ---- Q9 random walk mixing
def tv_curve(G, start, T, lazy=True):
    Aa = nx.to_numpy_array(G); dd = Aa.sum(1); P = Aa / dd[:, None]
    if lazy: P = 0.5 * (np.eye(len(Aa)) + P)
    pi = dd / dd.sum(); p = np.zeros(len(Aa)); p[start] = 1; out = []
    for t in range(T): out.append(0.5 * np.abs(p - pi).sum()); p = p @ P
    ev = np.sort(np.linalg.eigvals(P).real)[::-1]; ev2 = sorted(np.abs(np.linalg.eigvals(P)))[::-1]
    return np.array(out), ev, ev2
gs = [('complete $K_{30}$', nx.complete_graph(30)), ('cycle $C_{30}$', nx.cycle_graph(30)), ('$6\\times5$ grid', nx.convert_node_labels_to_integers(nx.grid_2d_graph(6, 5))), ('two $K_{15}$ + 1 edge', None)]
dg = nx.disjoint_union(nx.complete_graph(15), nx.complete_graph(15)); dg.add_edge(0, 15); gs[3] = (gs[3][0], dg)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.1)); T = 400
for (nm, g), ls in zip(gs, fs.LS):
    tv, ev, ev2 = tv_curve(g, 0, T); gap = 1 - ev2[1]; tmix = int(np.argmax(tv < 0.25)); print(nm, 'lazy gap', gap, 'lam2', ev2[1], 't_mix(1/4)', tmix, 'TV(100)', tv[100] if T > 100 else None)
    ax[0].semilogy(tv, ls, label=nm)
ax[0].set_ylim(1e-6, 1); ax[0].set_xlabel('step $t$'); ax[0].set_ylabel('total variation distance to $\\pi$'); ax[0].legend(fontsize=7)
tvn, _, _ = tv_curve(nx.cycle_graph(30), 0, 120, lazy=False); tvl, _, _ = tv_curve(nx.cycle_graph(30), 0, 120, lazy=True)
print('non-lazy even cycle TV at t=119,120', tvn[-2:], 'lazy', tvl[-1])
ax[1].plot(tvn, 'r-', label='plain walk on even cycle $C_{30}$'); ax[1].plot(tvl, 'k--', label='lazy walk'); ax[1].set_xlabel('step $t$'); ax[1].set_ylabel('total variation distance to $\\pi$'); ax[1].legend(fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch35_mixing')

# ---- Q10 PageRank
Pm = np.array([[0, .5, .5, 0], [0, 0, 1, 0], [1, 0, 0, 0], [0, 0, 1, 0.]]); al = 0.85
Gm = al * Pm + (1 - al) / 4 * np.ones((4, 4)); w_, V_ = np.linalg.eig(Gm.T); i = np.argmax(w_.real); pr = np.abs(V_[:, i].real); pr /= pr.sum(); print('PR small', pr, 'eigs', np.sort(np.abs(w_)))
x = np.ones(4)/4; print('iter1', x @ Gm, 'iter2', x @ Gm @ Gm)
n = 60; Adj = np.zeros((n, n))
for i in range(n): Adj[i, (i + 1) % n] = 1
for _ in range(8): i, j = rng.integers(0, n, 2); Adj[i, j] = 1
np.fill_diagonal(Adj, 0); outd = Adj.sum(1); Pn = Adj / outd[:, None]
fig, ax = plt.subplots(figsize=(5.0, 3.2))
for al, ls in zip([0.5, 0.85, 0.99], fs.LS):
    Gp = lambda x: al * (x @ Pn) + (1 - al) / n
    xt = np.ones(n) / n
    for _ in range(6000): xt = Gp(xt)
    x = np.zeros(n); x[0] = 1; err = []
    for it in range(300): err.append(np.abs(x - xt).sum()); x = Gp(x)
    err = np.array(err); ax.semilogy(err, ls, label='$\\alpha=%.2f$' % al); ax.semilogy(al**np.arange(300) * err[0], 'gray', lw=0.6)
    w2 = np.sort(np.abs(np.linalg.eigvals(al * Pn + (1 - al) / n)))[::-1]; print('alpha', al, '|lam2|', w2[1], 'iters to 1e-6', int(np.argmax(err < 1e-6)) if (err < 1e-6).any() else '>300', 'ln(1e-6)/ln(alpha)', np.log(1e-6)/np.log(al))
ax.set_ylim(1e-10, 3); ax.set_xlabel('power iteration $k$'); ax.set_ylabel('$\\|x_k-x_\\infty\\|_1$'); ax.legend(fontsize=8); fig.tight_layout(); fs.save(fig, 'ch35_pagerank')

# ---- Q11 pipe network (laminar)
mu, rho = 1.0e-3, 1000.0
Ld_ = {(0,1):(0.012,2.0),(0,2):(0.016,3.0),(1,2):(0.010,1.0),(1,3):(0.014,2.5),(2,4):(0.012,2.0),(3,4):(0.010,1.0),(3,5):(0.016,2.0),(4,5):(0.012,2.5)}
g = {e: np.pi * dl[0]**4 / (128 * mu * dl[1]) for e, dl in Ld_.items()}; print('conductances', {e: '%.3e' % v for e, v in g.items()})
Lw = np.zeros((6, 6))
for (i, j), gv in g.items(): Lw[i, i] += gv; Lw[j, j] += gv; Lw[i, j] -= gv; Lw[j, i] -= gv
Q0 = 1.0e-5; q = np.zeros(6); q[0] = Q0; q[5] = -Q0
p = np.zeros(6); p[:5] = np.linalg.solve(Lw[:5, :5], q[:5]); print('pressures Pa', p)
Qe = {e: g[e] * (p[e[0]] - p[e[1]]) for e in g}; print('flows m3/s', {e: '%.3e' % v for e, v in Qe.items()})
Re = {e: 4 * abs(Qe[e]) * rho / (np.pi * Ld_[e][0] * mu) for e in g}; print('Re', {e: round(v) for e, v in Re.items()})
print('div check', np.abs(Lw @ p - q).max(), 'dissipation sum Q^2/g', sum(Qe[e]**2 / g[e] for e in g), 'Q*dP', Q0 * (p[0] - p[5]))
Qp = dict(Qe); Qp[(0,1)] += 2e-6; Qp[(1,2)] += 2e-6; Qp[(0,2)] -= 2e-6
print('perturbed circulation dissipation', sum(Qp[e]**2 / g[e] for e in g))
print('Req', (p[0] - p[5]) / Q0)
fig, ax = plt.subplots(figsize=(6.0, 3.0))
for (i, j), v in Qe.items():
    ax.annotate('', xy=POS6[j] if v > 0 else POS6[i], xytext=POS6[i] if v > 0 else POS6[j], arrowprops=dict(arrowstyle='-|>', lw=0.6 + 9e5 * abs(v), color='b', shrinkA=11, shrinkB=11))
    xm = (np.array(POS6[i]) + np.array(POS6[j])) / 2; ax.text(xm[0] + 0.0, xm[1] + 0.0, '%.1f' % (abs(v) * 1e6), color='r', fontsize=8, ha='center', va='center', bbox=dict(fc='w', ec='none', pad=0.5))
for k in range(6): ax.plot(*POS6[k], 'ko', mfc='w', ms=22); ax.text(POS6[k][0], POS6[k][1] + 0.02, '%.0f' % p[k], ha='center', va='center', fontsize=8)
ax.set_xlim(-0.4, 4.0); ax.set_ylim(-0.4, 2.4); ax.set_aspect('equal'); ax.axis('off'); fig.tight_layout(); fs.save(fig, 'ch35_pipeflow', params=dict(Q0=Q0, mu=mu))

# ---- Q12 effective resistance
def reff(Lmat, i, j):
    Lp_ = np.linalg.pinv(Lmat); e = np.zeros(len(Lmat)); e[i] = 1; e[j] = -1; return e @ Lp_ @ e
Rs = [reff(L, i, j) for (i, j) in E6]; print('Reff edges', np.round(Rs, 4), 'Foster sum', sum(Rs), 'n-1', 5)
print('weighted Foster', sum(g[e] * (reff(Lw, *e)) for e in g)); print('Reff(0,5) unit', reff(L, 0, 5), 'commute time 2m R', 2 * 8 * reff(L, 0, 5))
Ts = []
for _ in range(20000):
    u = 0; t = 0; seen = False
    while True:
        u = rng.choice(np.nonzero(A[u])[0]); t += 1
        if not seen and u == 5: seen = True
        if seen and u == 0: break
    Ts.append(t)
print('commute sim', np.mean(Ts), '+-', np.std(Ts) / np.sqrt(len(Ts)))
L2 = L.copy(); A2 = A.copy(); A2[0, 5] = A2[5, 0] = 1; Lr = np.diag(A2.sum(1)) - A2; print('after adding edge 0-5: Reff', reff(Lr, 0, 5))
N = 121; Gg = nx.grid_2d_graph(N, N); idx = {v: k for k, v in enumerate(Gg.nodes())}; Lg = nx.laplacian_matrix(Gg).tocsc().astype(float)
c = idx[(60, 60)]; b = np.zeros(N*N); b[c] = 1; b -= b.mean()
from scipy.sparse.linalg import cg
phi, info = cg(Lg + 1e-10 * sp.eye(N*N), b, rtol=1e-12, maxiter=20000); print('cg', info)
rr = np.array([1,2,3,4,6,8,12,16,24,32]); Rg = [phi[c] - phi[idx[(60 + r, 60)]] for r in rr]; Rg = np.array(Rg)
# effective resistance to r: R = 2*(phi_c - phi_r) with unit current in at c and out spread; use pair formula via solver instead
Rg = []
for r in rr:
    b = np.zeros(N*N); b[c] = 1; b[idx[(60 + r, 60)]] = -1; ph, _ = cg(Lg + 1e-10 * sp.eye(N*N), b, rtol=1e-12, maxiter=20000); Rg.append(ph[c] - ph[idx[(60 + r, 60)]])
Rg = np.array(Rg); sl_, ic_ = np.polyfit(np.log(rr[3:7]), Rg[3:7], 1); print('R(r)', np.round(Rg, 4), 'fit slope', sl_, '1/pi', 1/np.pi, 'intercept', ic_)
fig, ax = plt.subplots(figsize=(5.0, 3.2)); ax.semilogx(rr, Rg, 'ko', ms=4, label='numerical, $121\\times121$ unit-resistor grid'); rf = np.linspace(1, 32, 100)
ax.semilogx(rf, sl_ * np.log(rf) + ic_, 'r--', label='fit on $r=4$ to $12$, slope $%.3f$' % sl_); ax.semilogx(rf, np.log(rf) / np.pi + ic_, 'b:', label='slope $1/\\pi=0.318$ (continuum)')
ax.set_xlabel('distance $r$ between the two nodes (grid spacings)'); ax.set_ylabel('effective resistance $R_{\\rm eff}$'); ax.legend(fontsize=8); fig.tight_layout(); fs.save(fig, 'ch35_reffgrid')
