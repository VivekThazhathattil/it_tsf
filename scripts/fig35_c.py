"""ch35 figures C: BFS, shortest paths, max-flow, MST, colouring and matching, complexity timings."""
import sys, os, time, heapq
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, networkx as nx, scipy.sparse as sp, scipy.sparse.csgraph as cg
from scipy import ndimage
from scipy.spatial import Delaunay
import figstyle as fs
import matplotlib.pyplot as plt
np.set_printoptions(precision=4, suppress=True, linewidth=150)
rng = np.random.default_rng(37)

# ---- Q21 BFS wall distance and flood fill
nx_, ny_ = 80, 50; X, Y = np.meshgrid(np.arange(nx_), np.arange(ny_), indexing='ij'); body = ((X - 30) / 12.0)**2 + ((Y - 25) / 6.0)**2 < 1
dist = -np.ones((nx_, ny_), int); q = []; ops = 0
for i in range(nx_):
    for j in range(ny_):
        if body[i, j]: dist[i, j] = 0; q.append((i, j))
head = 0; edges_examined = 0
while head < len(q):
    i, j = q[head]; head += 1
    for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
        a, b = i + di, j + dj
        if 0 <= a < nx_ and 0 <= b < ny_:
            edges_examined += 1
            if dist[a, b] < 0: dist[a, b] = dist[i, j] + 1; q.append((a, b))
nV = nx_ * ny_; nE = (nx_ - 1) * ny_ + nx_ * (ny_ - 1); print('V', nV, 'E', nE, 'visited', len(q), 'edges examined', edges_examined, '2E', 2 * nE)
eu = ndimage.distance_transform_edt(~body); print('max |graph-eucl|', np.abs(dist - eu).max(), 'max ratio graph/eucl', (dist[eu > 1] / eu[eu > 1]).max(), 'ratio min', (dist[eu > 1] / eu[eu > 1]).min(), 'max graph dist', dist.max())
ring = np.zeros((60, 40), bool); cx, cy = 30, 20
for i in range(60):
    for j in range(40):
        r = np.hypot(i - cx, j - cy)
        if 9 <= r < 10.5: ring[i, j] = True
ringgap = ring.copy(); ringgap[cx + 9:cx + 11, cy - 1:cy + 2] = False
l1, n1 = ndimage.label(~ring); l2, n2 = ndimage.label(~ringgap); print('components closed ring', n1, 'with gap', n2, 'sizes', np.bincount(l1.ravel())[1:], np.bincount(l2.ravel())[1:])
fig, ax = plt.subplots(1, 3, figsize=(9.6, 2.9), gridspec_kw=dict(width_ratios=[1.5, 1, 1]))
ax[0].imshow(np.where(body, 1.0, np.nan).T, origin='lower', cmap='Greys', vmin=0, vmax=1.5); ax[0].contour(X, Y, eu, levels=[4, 8, 12, 16], colors='r', linewidths=1.0, linestyles='--'); ax[0].contour(X, Y, dist, levels=[4, 8, 12, 16], colors='b', linewidths=1.0)
ax[0].set_aspect('equal'); ax[0].set_xlim(0, 80); ax[0].set_ylim(0, 50); ax[0].set_xlabel('$i$'); ax[0].set_ylabel('$j$')
ax[0].plot([], [], 'b-', label='BFS distance'); ax[0].plot([], [], 'r--', label='Euclidean distance'); ax[0].legend(fontsize=7, loc='upper center', ncol=2, bbox_to_anchor=(0.5, 1.22))
for a_, lab, tt in zip(ax[1:], [l1, l2], ['(b)', '(c)']):
    a_.imshow(np.where(lab == 0, 0, lab).T, origin='lower', cmap='Set1_r' if False else 'tab10', vmin=0, vmax=9, interpolation='nearest', alpha=0.85); a_.imshow(np.ma.masked_where(~(ring if lab is l1 else ringgap), ring).T, origin='lower', cmap='Greys', vmin=0, vmax=1, interpolation='nearest')
    a_.set_xlabel('$i$'); a_.set_ylabel('$j$')
ax[0].text(-0.15, 1.0, '(a)', transform=ax[0].transAxes); ax[1].text(-0.25, 1.0, '(b)', transform=ax[1].transAxes); ax[2].text(-0.25, 1.0, '(c)', transform=ax[2].transAxes)
fig.tight_layout(); fs.save(fig, 'ch35_bfs', params=dict(grid=(nx_, ny_)))

# ---- Q22 shortest path metrics
N = 90; xs = np.arange(-N, N + 1); XX, YY = np.meshgrid(xs, xs, indexing='ij'); R = np.hypot(XX, YY)
def lattice_dist(moves):
    n = 2 * N + 1; idx = lambda i, j: i * n + j; rows = []; cols = []; w = []
    for i in range(n):
        for j in range(n):
            for (a, b) in moves:
                ii, jj = i + a, j + b
                if 0 <= ii < n and 0 <= jj < n: rows.append(idx(i, j)); cols.append(idx(ii, jj)); w.append(np.hypot(a, b))
    Wm = sp.csr_matrix((w, (rows, cols)), shape=(n * n, n * n)); return cg.dijkstra(Wm, indices=idx(N, N)).reshape(n, n)
m4 = [(1, 0), (-1, 0), (0, 1), (0, -1)]; m8 = m4 + [(1, 1), (1, -1), (-1, 1), (-1, -1)]; m16 = m8 + [(a, b) for a in (-2, 2) for b in (-1, 1)] + [(b, a) for a in (-2, 2) for b in (-1, 1)]
res = {}
for nm, mv in [('4', m4), ('8', m8), ('16', m16)]:
    D = lattice_dist(mv); msk = R > 5; rt = D[msk] / R[msk]; res[nm] = D; print('neighbours', nm, 'ratio max', rt.max(), 'min', rt.min(), 'mean', rt.mean())
print('theory 8: 1/cos(pi/8)=', 1 / np.cos(np.pi / 8), ' 4: sqrt2=', np.sqrt(2))
fig, ax = plt.subplots(figsize=(4.0, 4.0)); th = np.linspace(0, 2 * np.pi, 400); ax.plot(40 * np.cos(th), 40 * np.sin(th), 'k-', label='exact (circle)')
for (nm, c, ls) in [('4', 'r', '--'), ('8', 'b', '-.'), ('16', 'g', ':')]:
    cs = ax.contour(XX, YY, res[nm], levels=[40], colors=c, linestyles=ls, linewidths=1.3); ax.plot([], [], c + ls, label='%s neighbours' % nm)
ax.set_aspect('equal'); ax.set_xlim(-56, 56); ax.set_ylim(-56, 56); ax.set_xlabel('$x$ (grid spacings)'); ax.set_ylabel('$y$ (grid spacings)'); ax.legend(fontsize=8, loc='lower center', ncol=2); fig.tight_layout(); fs.save(fig, 'ch35_dijk', params=dict(N=N))
# Dijkstra trace on 5-node example
Wd = {'A': {'B': 4, 'C': 2}, 'B': {'A': 4, 'C': 1, 'D': 5}, 'C': {'A': 2, 'B': 1, 'D': 8, 'E': 10}, 'D': {'B': 5, 'C': 8, 'E': 2}, 'E': {'C': 10, 'D': 2}}
dd = {k: np.inf for k in Wd}; dd['A'] = 0; pq = [(0, 'A')]; done = []
while pq:
    d0, u = heapq.heappop(pq)
    if u in done: continue
    done.append(u); print('settle', u, d0)
    for v, w in Wd[u].items():
        if d0 + w < dd[v]: dd[v] = d0 + w; heapq.heappush(pq, (dd[v], v))
print('dijkstra', dd)
Gn = nx.DiGraph(); Gn.add_weighted_edges_from([('s', 'a', 4), ('s', 'b', 5), ('a', 'b', -3), ('b', 't', 2), ('a', 't', 6)]); print('BF', nx.bellman_ford_path_length(Gn, 's', 't'), nx.bellman_ford_path(Gn, 's', 't'))

# ---- Q23 max flow
Gf = nx.DiGraph(); cap = [('s','a',10),('s','b',8),('a','b',2),('a','c',4),('a','d',5),('b','d',6),('c','t',8),('d','c',3),('d','t',6)]
for u, v, c in cap: Gf.add_edge(u, v, capacity=c)
val, fl = nx.maximum_flow(Gf, 's', 't'); cv, (S_, T_) = nx.minimum_cut(Gf, 's', 't'); print('maxflow', val, 'mincut', cv, 'S', sorted(S_), 'T', sorted(T_))
print({(u, v): fl[u][v] for u, v, c in cap}); cutedges = [(u, v, c) for u, v, c in cap if u in S_ and v in T_]; print('cut edges', cutedges, sum(c for _, _, c in cutedges))
# augmenting-path trace by Edmonds-Karp
res_ = {(u, v): c for u, v, c in cap}; res_.update({(v, u): res_.get((v, u), 0) for u, v, c in cap}); adj = {}
for (u, v) in res_: adj.setdefault(u, []).append(v)
flow = 0; step = 0
while True:
    par = {'s': None}; dq = ['s']
    for u in dq:
        for v in adj[u]:
            if v not in par and res_[(u, v)] > 0: par[v] = u; dq.append(v)
    if 't' not in par: break
    path = []; v = 't'
    while v: path.append(v); v = par[v]
    path = path[::-1]; bott = min(res_[(path[i], path[i + 1])] for i in range(len(path) - 1)); step += 1
    for i in range(len(path) - 1): res_[(path[i], path[i + 1])] -= bott; res_[(path[i + 1], path[i])] += bott
    flow += bott; print('augment', step, path, 'bottleneck', bott, 'total', flow)
posf = {'s': (0, 1), 'a': (1, 2), 'b': (1, 0), 'c': (3, 2), 'd': (3, 0), 't': (4, 1)}
fig, ax = plt.subplots(figsize=(6.0, 3.2))
for u, v, c in cap:
    iscut = (u, v, c) in cutedges; ax.annotate('', xy=posf[v], xytext=posf[u], arrowprops=dict(arrowstyle='-|>', lw=0.8 + 0.35 * fl[u][v], color='r' if iscut else 'b', shrinkA=12, shrinkB=12))
    xm = (np.array(posf[u]) + np.array(posf[v])) / 2; off = np.array([0.0, 0.0]); ax.text(xm[0], xm[1], '%d/%d' % (fl[u][v], c), fontsize=8, ha='center', va='center', bbox=dict(fc='w', ec='none', pad=0.6))
for k, p_ in posf.items(): ax.plot(*p_, 'ko', mfc='lightgray', ms=22); ax.text(p_[0], p_[1], k, ha='center', va='center')
ax.set_xlim(-0.4, 4.4); ax.set_ylim(-0.4, 2.4); ax.axis('off'); fig.tight_layout(); fs.save(fig, 'ch35_maxflow')

# ---- Q24 MST
def emst(P):
    tri = Delaunay(P); e = set()
    for s in tri.simplices:
        for a, b in ((0, 1), (1, 2), (0, 2)): e.add(tuple(sorted((s[a], s[b]))))
    e = np.array(sorted(e)); w = np.hypot(*(P[e[:, 0]] - P[e[:, 1]]).T); M = sp.coo_matrix((w, (e[:, 0], e[:, 1])), shape=(len(P),) * 2).tocsr(); T = cg.minimum_spanning_tree(M).tocoo(); return T
Pc = np.r_[0.06 * rng.standard_normal((25, 2)) + [0.2, 0.75], 0.05 * rng.standard_normal((25, 2)) + [0.75, 0.7], 0.07 * rng.standard_normal((30, 2)) + [0.5, 0.2]]
T = emst(Pc); print('MST edges', T.nnz, 'n-1', len(Pc) - 1, 'total length', T.data.sum()); o = np.argsort(-T.data); print('longest 4 edges', T.data[o[:4]], 'median edge', np.median(T.data))
Tg = nx.Graph(); Tg.add_nodes_from(range(len(Pc))); Tg.add_weighted_edges_from(zip(T.row, T.col, T.data)); cut2 = [(T.row[k], T.col[k]) for k in o[:2]]; Tg2 = Tg.copy(); Tg2.remove_edges_from(cut2); comps = list(nx.connected_components(Tg2)); print('clusters after cutting 2 longest', sorted(len(c) for c in comps))
nsz = np.array([100, 300, 1000, 3000, 10000, 30000, 100000]); cst = []
for n in nsz:
    vals = []
    for _ in range(3): P_ = rng.random((n, 2)); vals.append(emst(P_).data.sum() / np.sqrt(n))
    cst.append(np.mean(vals))
print('L/sqrt(nA)', dict(zip(nsz, np.round(cst, 4))))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.1))
for k in range(T.nnz): 
    a, b = T.row[k], T.col[k]; iscut = (a, b) in cut2 or (b, a) in cut2; ax[0].plot(*zip(Pc[a], Pc[b]), 'r--' if iscut else 'k-', lw=1.6 if iscut else 0.8)
ax[0].plot(Pc[:, 0], Pc[:, 1], 'bo', ms=3); ax[0].set_aspect('equal'); ax[0].set_xlabel('$x$'); ax[0].set_ylabel('$y$')
ax[1].semilogx(nsz, cst, 'ko-', ms=4); ax[1].set_xlabel('number of points $n$'); ax[1].set_ylabel('MST length $/\\sqrt{nA}$'); ax[1].set_ylim(0.5, 0.75)
ax[0].text(-0.2, 1.0, '(a)', transform=ax[0].transAxes); ax[1].text(-0.2, 1.0, '(b)', transform=ax[1].transAxes); fig.tight_layout(); fs.save(fig, 'ch35_mst')

# ---- Q25 colouring + RB Gauss-Seidel + matching
Pm = rng.random((150, 2)); tri = Delaunay(Pm); Gm = nx.Graph()
for s in tri.simplices:
    for a, b in ((0, 1), (1, 2), (0, 2)): Gm.add_edge(int(s[a]), int(s[b]))
dmax = max(dict(Gm.degree()).values()); res_col = {}
for strat in ['largest_first', 'smallest_last', 'random_sequential']: c = nx.greedy_color(Gm, strategy=strat); res_col[strat] = max(c.values()) + 1; print('greedy', strat, res_col[strat])
print('Delta', dmax, 'bound Delta+1', dmax + 1, 'clique number', max(len(c) for c in nx.find_cliques(Gm)))
col = nx.greedy_color(Gm, strategy='smallest_last')
def gs_iters(n, kind, tol=1e-6, maxit=20000):
    h = 1.0 / (n + 1); u = np.zeros((n + 2, n + 2)); f = np.ones((n, n)); r0 = None; hist = []
    def resid(u): return np.linalg.norm(f - (4 * u[1:-1, 1:-1] - u[2:, 1:-1] - u[:-2, 1:-1] - u[1:-1, 2:] - u[1:-1, :-2]) / h**2)
    r0 = resid(u); ii, jj = np.meshgrid(np.arange(1, n + 1), np.arange(1, n + 1), indexing='ij'); red = (ii + jj) % 2 == 0
    for it in range(maxit):
        if kind == 'jacobi': un = u.copy(); un[1:-1, 1:-1] = 0.25 * (u[2:, 1:-1] + u[:-2, 1:-1] + u[1:-1, 2:] + u[1:-1, :-2] + h**2 * f); u = un
        elif kind == 'rb':
            for m in (red, ~red):
                nb = np.zeros_like(u); nb[1:-1, 1:-1] = 0.25 * (u[2:, 1:-1] + u[:-2, 1:-1] + u[1:-1, 2:] + u[1:-1, :-2] + h**2 * f); core = u[1:-1, 1:-1]; core[m] = nb[1:-1, 1:-1][m]
        else:
            for i in range(1, n + 1):
                for j in range(1, n + 1): u[i, j] = 0.25 * (u[i + 1, j] + u[i - 1, j] + u[i, j + 1] + u[i, j - 1] + h**2 * f[i - 1, j - 1])
        rr = resid(u) / r0; hist.append(rr)
        if rr < tol: break
    return it + 1, np.array(hist)
n = 20; rho = np.cos(np.pi / (n + 1)); out = {}
for kind in ['jacobi', 'gs', 'rb']: out[kind] = gs_iters(n, kind); print(kind, 'iterations to 1e-6', out[kind][0])
print('theory jacobi', np.log(1e-6) / np.log(rho), 'gs', np.log(1e-6) / np.log(rho**2), 'rho', rho)
fig, ax = plt.subplots(1, 3, figsize=(9.6, 2.9)); gx, gy = np.meshgrid(np.arange(12), np.arange(12), indexing='ij')
ax[0].scatter(gx.ravel(), gy.ravel(), c=np.where((gx + gy).ravel() % 2 == 0, 'r', 'k'), s=60); ax[0].set_aspect('equal'); ax[0].set_xlabel('$i$'); ax[0].set_ylabel('$j$')
ncol = max(col.values()) + 1; cmap = plt.get_cmap('tab10')
ax[1].triplot(Pm[:, 0], Pm[:, 1], tri.simplices, color='gray', lw=0.4); ax[1].scatter(Pm[:, 0], Pm[:, 1], c=[cmap(col[i]) for i in range(len(Pm))], s=22, edgecolors='k', linewidths=0.4); ax[1].set_aspect('equal'); ax[1].set_xlabel('$x$'); ax[1].set_ylabel('$y$')
for kind, ls, lab in [('jacobi', 'k-', 'Jacobi'), ('gs', 'r--', 'Gauss--Seidel, lexicographic'), ('rb', 'b-.', 'Gauss--Seidel, red--black')]: ax[2].semilogy(out[kind][1], ls, label=lab)
ax[2].set_xlabel('iteration'); ax[2].set_ylabel('relative residual'); ax[2].legend(fontsize=7)
for a_, tt in zip(ax, ['(a)', '(b)', '(c)']): a_.text(-0.2, 1.0, tt, transform=a_.transAxes)
fig.tight_layout(); fs.save(fig, 'ch35_colour', params=dict(n=n))
from scipy.optimize import linear_sum_assignment
Cm = rng.integers(1, 10, (5, 5)); r_, c_ = linear_sum_assignment(Cm); print('cost matrix\n', Cm, '\nassign', list(zip(r_, c_)), 'cost', Cm[r_, c_].sum())
Bg = nx.bipartite.random_graph(7, 7, 0.3, seed=5); top = set(range(7)); mt = nx.bipartite.hopcroft_karp_matching(Bg, top); msz = len(mt) // 2; vc = nx.bipartite.to_vertex_cover(Bg, mt, top); print('matching size', msz, 'min vertex cover', len(vc), 'edges', Bg.number_of_edges())
brute = max(len(m) for m in [list(s) for s in [nx.max_weight_matching(Bg, maxcardinality=True)]]); print('check via blossom', brute)

# ---- Q26 timings
def rnd_graph(n, deg=6):
    m = n * deg // 2; i = rng.integers(0, n, m); j = rng.integers(0, n, m); k = i != j; i, j = i[k], j[k]; w = rng.random(len(i)) + 0.1
    M = sp.coo_matrix((w, (i, j)), shape=(n, n)).tocsr(); return (M + M.T).tocsr()
def tmed(f, rep=3): 
    ts = []
    for _ in range(rep): t0 = time.perf_counter(); f(); ts.append(time.perf_counter() - t0)
    return np.median(ts)
ns_ = np.array([1000, 3000, 10000, 30000, 100000, 300000]); T_ = {k: [] for k in ['BFS', 'Dijkstra', 'MST', 'max-flow']}
for n in ns_:
    M = rnd_graph(n); Mi = M.copy(); Mi.data = np.ceil(Mi.data * 9).astype(np.int32); Mi = Mi.astype(np.int32)
    T_['BFS'].append(tmed(lambda: cg.breadth_first_order(M, 0, directed=False))); T_['Dijkstra'].append(tmed(lambda: cg.dijkstra(M, directed=False, indices=0)))
    T_['MST'].append(tmed(lambda: cg.minimum_spanning_tree(M))); T_['max-flow'].append(tmed(lambda: cg.maximum_flow(sp.csr_matrix(Mi), 0, n - 1), rep=1) if n <= 100000 else np.nan)
    print('n', n, {k: '%.4f' % v[-1] for k, v in T_.items()})
nf = np.array([100, 200, 400, 800]); Tf = []
for n in nf:
    M = rnd_graph(n); Tf.append(tmed(lambda: cg.floyd_warshall(M, directed=False), rep=2))
print('floyd', Tf, 'slope', np.polyfit(np.log(nf), np.log(Tf), 1)[0])
fig, ax = plt.subplots(figsize=(5.2, 3.4))
for (k, v), ls in zip(T_.items(), ['ko-', 'rs--', 'b^-.', 'gd:']):
    v = np.array(v); ok = ~np.isnan(v); ax.loglog(ns_[ok], v[ok], ls, ms=4, label=k); sl = np.polyfit(np.log(ns_[ok][-4:]), np.log(v[ok][-4:]), 1)[0]; print(k, 'slope (last four)', sl)
ax.loglog(nf, Tf, 'm*-', ms=5, label='Floyd--Warshall'); ax.loglog(ns_, 3e-8 * ns_, color='gray', lw=0.6); ax.loglog(nf, 2e-9 * nf**3, color='gray', lw=0.6, ls='--')
ax.set_xlabel('number of nodes $n$ (average degree 6)'); ax.set_ylabel('run time (s)'); ax.legend(fontsize=7, loc='upper left'); fig.tight_layout(); fs.save(fig, 'ch35_timing')
