"""ch35 figures B: spectral clustering, SBM, graph Fourier transform and filtering, GCN, over-smoothing, WL, graph transformers."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, networkx as nx, scipy.sparse as sp, scipy.sparse.linalg as sla
from scipy.cluster.vq import kmeans2
from scipy.spatial import cKDTree, Delaunay
import figstyle as fs
import matplotlib.pyplot as plt
np.set_printoptions(precision=4, suppress=True, linewidth=150)
rng = np.random.default_rng(36)
def knn_graph(P, k, sig=None):
    tr = cKDTree(P); dd, ii = tr.query(P, k + 1); n = len(P); W = np.zeros((n, n))
    for i in range(n):
        for d_, j in zip(dd[i, 1:], ii[i, 1:]): W[i, j] = d_
    M = (W > 0) | (W.T > 0); D = np.maximum(W, W.T)
    s = sig if sig else D[M].mean()
    Wt = np.where(M, np.exp(-(D / s)**2), 0.0); return Wt, M.astype(float)

# ---- Q13 spectral clustering on two moons
n = 300; t = rng.random(n // 2) * np.pi
m1 = np.c_[np.cos(t), np.sin(t)]; m2 = np.c_[1 - np.cos(t), 0.5 - np.sin(t)]
P = np.r_[m1, m2] + 0.11 * rng.standard_normal((n, 2)); truth = np.r_[np.zeros(n // 2), np.ones(n // 2)]
def acc(l): a = np.mean(l == truth); return max(a, 1 - a)
best = None
for s in range(10):
    c, lab = kmeans2(P, 2, minit='++', seed=s); 
    if best is None: best = lab
lab_km = best; print('kmeans acc', acc(lab_km))
W, M = knn_graph(P, 10); d = W.sum(1); Ls = np.eye(n) - W / np.sqrt(np.outer(d, d)); w, V = np.linalg.eigh(Ls); print('sym Laplacian lam1..4', w[:4])
f = V[:, 1] / np.sqrt(d); lab_sp = (f > 0).astype(int); print('spectral acc', acc(lab_sp))
Lc = np.diag(M.sum(1)) - M; S = (np.arange(6) < 3); AA = np.zeros((6, 6))
for i, j in [(0,1),(0,2),(1,2),(1,3),(2,4),(3,4),(3,5),(4,5)]: AA[i, j] = AA[j, i] = 1
L6 = np.diag(AA.sum(1)) - AA; cut = AA[np.ix_(S, ~S)].sum(); rc = cut * (1 / S.sum() + 1 / (~S).sum()); ff = np.where(S, np.sqrt((~S).sum() / S.sum()), -np.sqrt(S.sum() / (~S).sum()))
print('RatioCut', rc, 'f^T L f / n', ff @ L6 @ ff / 6, 'f.1', ff.sum(), '|f|^2', ff @ ff)
fig, ax = plt.subplots(1, 3, figsize=(9.0, 2.9))
for a_, lab_, tt in zip(ax[:2], [lab_km, lab_sp], ['(a)', '(b)']):
    a_.scatter(P[lab_ == 0, 0], P[lab_ == 0, 1], c='k', s=8); a_.scatter(P[lab_ == 1, 0], P[lab_ == 1, 1], c='r', s=8, marker='s'); a_.set_aspect('equal'); a_.set_xlabel('$x$'); a_.set_ylabel('$y$'); a_.text(-0.2, 1.0, tt, transform=a_.transAxes)
order = np.argsort(f); ax[2].scatter(np.arange(n), f[order], c=np.where(truth[order] == 0, 'k', 'r'), s=6); ax[2].axhline(0, color='gray', lw=0.5)
ax[2].set_xlabel('points sorted by Fiedler value'); ax[2].set_ylabel('Fiedler vector $D^{-1/2}u_2$'); ax[2].text(-0.25, 1.0, '(c)', transform=ax[2].transAxes)
fig.tight_layout(); fs.save(fig, 'ch35_spectral', params=dict(n=n, k=10))

# ---- Q14 SBM
def sbm(n, a, b):
    z = np.r_[np.ones(n // 2), -np.ones(n // 2)]; I, J = np.triu_indices(n, 1); pr = np.where(z[I] == z[J], a / n, b / n); m = rng.random(len(I)) < pr
    A = sp.coo_matrix((np.ones(m.sum()), (I[m], J[m])), shape=(n, n)); A = (A + A.T).tocsr(); return A, z
n = 2000; tot = 16; dif = np.arange(0, 12.1, 1.0); ra = []; rb = []
for df in dif:
    a = (tot + df) / 2; b = (tot - df) / 2; xa = []; xb = []
    for _ in range(6):
        A, z = sbm(n, a, b); c = (a + b) / 2; dg = np.asarray(A.sum(1)).ravel()
        w_, v_ = sla.eigsh(A.astype(float), k=2, which='LA'); u = v_[:, np.argsort(w_)[0]]; xa.append(abs(np.mean(np.sign(u) * z)))
        r = np.sqrt(c); H = (r**2 - 1) * sp.eye(n) - r * A + sp.diags(dg); w2, v2 = sla.eigsh(H, k=3, which='SA'); u2 = v2[:, np.argsort(w2)[1]]; xb.append(abs(np.mean(np.sign(u2) * z)))
    ra.append(np.mean(xa)); rb.append(np.mean(xb)); print('a-b', df, 'adj', ra[-1], 'BH', rb[-1])
print('threshold a-b', np.sqrt(2 * tot))
fig, ax = plt.subplots(figsize=(5.0, 3.2)); ax.plot(dif, ra, 'ko-', ms=4, label='adjacency matrix, 2nd eigenvector'); ax.plot(dif, rb, 'rs--', ms=4, label='Bethe--Hessian $H(\\sqrt{c})$')
ax.axvline(np.sqrt(2 * tot), color='b', ls=':', label='threshold $a-b=\\sqrt{2(a+b)}$'); ax.set_xlabel('$a-b$ at fixed $a+b=16$'); ax.set_ylabel('overlap with true groups $|2\\,\\mathrm{acc}-1|$'.replace('2\\,\\mathrm{acc}-1', '2q-1')); ax.legend(fontsize=8, loc='upper left'); fig.tight_layout(); fs.save(fig, 'ch35_sbm', params=dict(n=n, tot=tot, trials=6))
print('note: overlap = |mean(sign(u)*z)| = |2q-1|, q = fraction correct')

# ---- sensor graph
ns = 300; Ps = rng.random((ns, 2)); Ws, Ms = knn_graph(Ps, 8); Lw = np.diag(Ws.sum(1)) - Ws; lam, U = np.linalg.eigh(Lw)
sig = lambda P_: np.sin(2 * np.pi * P_[:, 0]) * np.cos(np.pi * P_[:, 1]) + 0.5 * P_[:, 0]
s0 = sig(Ps); s0 = s0 - s0.mean(); sd = 0.3; noise = sd * rng.standard_normal(ns); print('signal std', s0.std(), 'noise', sd, 'lam range', lam[:3], lam[-1])
# ---- Q15 GFT
nc = 64; C = nx.cycle_graph(nc); Lc_ = nx.laplacian_matrix(C).toarray().astype(float); lc, Uc = np.linalg.eigh(Lc_); jj = np.arange(nc)
x = np.cos(2 * np.pi * 3 * jj / nc) + 0.5 * np.sin(2 * np.pi * 7 * jj / nc); xh = Uc.T @ x; X = np.fft.fft(x)
for k in [3, 7, 10]:
    sel = np.abs(lc - (2 - 2 * np.cos(2 * np.pi * k / nc))) < 1e-9; print('k', k, 'GFT energy in eigenspace', np.sum(xh[sel]**2), 'DFT', (abs(X[k])**2 + abs(X[nc - k])**2) / nc)
sch = np.array([np.sum(np.sign(U[Ms.nonzero()[0], k]) != np.sign(U[Ms.nonzero()[1], k])) / 2 for k in range(ns)]); print('corr(lambda, sign-change edges)', np.corrcoef(lam, sch)[0, 1], 'nedges', Ms.sum() / 2)
ah = U.T @ s0; nh = U.T @ noise; cum = np.cumsum(ah**2) / np.sum(ah**2); print('energy fraction in lowest 10, 20, 40 modes', cum[9], cum[19], cum[39])
fig, ax = plt.subplots(1, 3, figsize=(9.0, 2.9))
sc = ax[0].scatter(Ps[:, 0], Ps[:, 1], c=s0, cmap='coolwarm', s=14); ax[0].set_aspect('equal'); ax[0].set_xlabel('$x$'); ax[0].set_ylabel('$y$')
ax[1].semilogy(lam, ah**2, 'ko', ms=3, label='smooth signal'); ax[1].semilogy(lam, nh**2, 'r.', ms=4, label='white noise'); ax[1].set_xlabel('graph frequency $\\lambda_k$'); ax[1].set_ylabel('$\\hat s_k^2$'); ax[1].set_ylim(1e-11, 3); ax[1].legend(fontsize=8, loc='lower left')
ax[2].scatter(lam, sch / (Ms.sum() / 2), c='b', s=6); ax[2].set_xlabel('graph frequency $\\lambda_k$'); ax[2].set_ylabel('sign-change fraction')
for a_, tt in zip(ax, ['(a)', '(b)', '(c)']): a_.text(-0.22, 1.0, tt, transform=a_.transAxes)
fig.tight_layout(); fs.save(fig, 'ch35_gft', params=dict(n=ns))

# ---- Q16 filtering
y = s0 + noise; mse0 = np.mean((y - s0)**2); yh = U.T @ y
def mse_h(h): return np.mean((U @ (h * yh) - s0)**2)
als = np.logspace(-3, 1.5, 60); mt = [mse_h(1 / (1 + a * lam)) for a in als]; mh = [mse_h(np.exp(-a * lam)) for a in als]
kk = np.arange(1, 120); ml = [mse_h((np.arange(ns) < k).astype(float)) for k in kk]
print('noisy mse', mse0, 'best tikhonov', min(mt), als[np.argmin(mt)], 'best heat', min(mh), als[np.argmin(mh)], 'best lowpass', min(ml), kk[np.argmin(ml)])
Au = Ms.copy(); np.fill_diagonal(Au, 0); Lu = np.diag(Au.sum(1)) - Au; Pm = np.eye(ns) - 0.1 * Lu + 0.002 * Lu @ Lu
G = nx.from_numpy_array(Au); dist = dict(nx.all_pairs_shortest_path_length(G)); viol = sum(1 for i in range(ns) for j in range(ns) if abs(Pm[i, j]) > 1e-12 and dist[i].get(j, 99) > 2)
print('degree-2 poly filter nonzero entries beyond 2 hops', viol)
bestal = als[np.argmin(mt)]; ysm = U @ ((1 / (1 + bestal * lam)) * yh)
fig, ax = plt.subplots(1, 3, figsize=(9.0, 2.9)); lg = np.linspace(0, lam.max() * 0.5, 300)
ax[0].plot(lg, 1 / (1 + bestal * lg), 'k-', label='Tikhonov $\\alpha=%.2f$' % bestal); ax[0].plot(lg, np.exp(-als[np.argmin(mh)] * lg), 'r--', label='heat $t=%.2f$' % als[np.argmin(mh)])
ax[0].set_xlabel('graph frequency $\\lambda$'); ax[0].set_ylabel('filter response $h(\\lambda)$'); ax[0].legend(fontsize=8)
ax[1].loglog(als, mt, 'k-', label='Tikhonov'); ax[1].loglog(als, mh, 'r--', label='heat kernel'); ax[1].axhline(mse0, color='b', ls=':', label='noisy input'); ax[1].set_xlabel('smoothing $\\alpha$ (or $t$)'); ax[1].set_ylabel('mean-square error'); ax[1].legend(fontsize=8)
ax[2].scatter(Ps[:, 0], Ps[:, 1], c=ysm, cmap='coolwarm', s=14, vmin=s0.min(), vmax=s0.max()); ax[2].set_aspect('equal'); ax[2].set_xlabel('$x$'); ax[2].set_ylabel('$y$')
for a_, tt in zip(ax, ['(a)', '(b)', '(c)']): a_.text(-0.22, 1.0, tt, transform=a_.transAxes)
fig.tight_layout(); fs.save(fig, 'ch35_gfilter', params=dict(sd=sd))

# ---- Q17 GCN example
A3 = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0.]]); At = A3 + np.eye(3); dt = At.sum(1); Ah = At / np.sqrt(np.outer(dt, dt)); X = np.array([[1, 0], [0, 1], [1, 1.]]); Wm = np.array([[1, -1], [0.5, 1.]])
print('Ahat=\n', Ah); print('AhX=\n', Ah @ X); Z = Ah @ X @ Wm; print('Z=\n', Z); print('H=relu(Z)=\n', np.maximum(Z, 0)); print('Ahat eig', np.linalg.eigvalsh(Ah))
Ak = nx.to_numpy_array(nx.karate_club_graph(), weight=None); n_ = len(Ak); pm = rng.permutation(n_); Pp = np.eye(n_)[pm]
def layer(Ad, H, Wl): At_ = Ad + np.eye(len(Ad)); dd = At_.sum(1); return np.maximum(At_ / np.sqrt(np.outer(dd, dd)) @ H @ Wl, 0)
Hx = rng.standard_normal((n_, 4)); Wl = rng.standard_normal((4, 4)); o1 = Pp @ layer(Ak, Hx, Wl); o2 = layer(Pp @ Ak @ Pp.T, Pp @ Hx, Wl); print('equivariance max diff', np.abs(o1 - o2).max())

# ---- Q18 over-smoothing
At_ = Ak + np.eye(n_); dd = At_.sum(1); Ah = At_ / np.sqrt(np.outer(dd, dd)); ev = np.sort(np.abs(np.linalg.eigvalsh(Ah)))[::-1]; mu2 = ev[1]; print('karate mu1, mu2, mu_min', ev[0], mu2, np.linalg.eigvalsh(Ah)[0])
q = np.sqrt(dd); q /= np.linalg.norm(q); Pr = np.eye(n_) - np.outer(q, q)
dist_ = lambda H: np.linalg.norm(Pr @ H) / max(np.linalg.norm(H), 1e-300)
X0 = rng.standard_normal((n_, 8)); K = 60; c1 = [dist_(X0)]; c2 = [dist_(X0)]; c3 = [dist_(X0)]; c4 = [dist_(X0)]
H1 = X0.copy(); H2 = X0.copy(); H3 = X0.copy(); H4 = X0.copy(); beta = 0.1
Wo = np.linalg.qr(rng.standard_normal((8, 8)))[0]
for k in range(K):
    H1 = Ah @ H1; H2 = np.maximum(Ah @ H2 @ Wo, 0); H3 = (1 - beta) * Ah @ H3 + beta * X0; H4 = H4 + 0.5 * (Ah @ H4 - H4)
    c1.append(dist_(H1)); c2.append(dist_(H2)); c3.append(dist_(H3)); c4.append(dist_(H4))
print('rel dist after 10,30,60 (linear):', np.array(c1)[[10, 30, 60]], 'mu2^k', c1[0]*mu2**np.array([10, 30, 60]))
print('relu orthogonal W:', np.array(c2)[[10, 30, 60]], 'initial residual', np.array(c3)[[10, 30, 60]])
print('abs dist plain 60', c1[-1], 'ReLU 60', c2[-1], 'resid', c3[-1])
fig, ax = plt.subplots(figsize=(5.0, 3.2)); kk_ = np.arange(K + 1)
ax.semilogy(kk_, np.array(c1), 'k-', label='linear GCN, $\\hat A^kX$'); ax.semilogy(kk_, np.array(c2), 'r--', label='ReLU, orthogonal $W$'); ax.semilogy(kk_, np.array(c3), 'b-.', label='initial residual $\\beta=0.1$')
ax.semilogy(kk_, c1[0] * mu2**kk_, color='gray', ls=':', label='$\\mu_2^{\\,k}$'); ax.set_xlabel('number of layers $k$'); ax.set_ylabel('relative non-smooth part'); ax.legend(fontsize=8); ax.set_ylim(1e-4, 2); fig.tight_layout(); fs.save(fig, 'ch35_oversmooth', params=dict(mu2=mu2))

# ---- Q19 WL
def wl_hist(G, it=4):
    col = {v: 0 for v in G}
    for _ in range(it):
        sig_ = {v: (col[v], tuple(sorted(col[u] for u in G[v]))) for v in G}; ids = {s: i for i, s in enumerate(sorted(set(sig_.values())))}; col = {v: ids[sig_[v]] for v in G}
    return sorted(np.bincount(list(col.values())).tolist())
C6 = nx.cycle_graph(6); T2 = nx.disjoint_union(nx.cycle_graph(3), nx.cycle_graph(3)); print('WL hist C6', wl_hist(C6), 'T2', wl_hist(T2), 'hash equal', nx.weisfeiler_lehman_graph_hash(C6) == nx.weisfeiler_lehman_graph_hash(T2))
print('Lap spectra', np.linalg.eigvalsh(nx.laplacian_matrix(C6).toarray().astype(float)), np.linalg.eigvalsh(nx.laplacian_matrix(T2).toarray().astype(float)))
print('triangles', np.trace(np.linalg.matrix_power(nx.to_numpy_array(C6), 3)) / 6, np.trace(np.linalg.matrix_power(nx.to_numpy_array(T2), 3)) / 6, 'components', nx.number_connected_components(C6), nx.number_connected_components(T2))
P4 = nx.path_graph(4); S4 = nx.star_graph(3); print('WL P4 vs star', wl_hist(P4), wl_hist(S4))
fig, ax = plt.subplots(1, 2, figsize=(5.6, 2.4))
pos1 = {i: (np.cos(2 * np.pi * i / 6), np.sin(2 * np.pi * i / 6)) for i in range(6)}; pos2 = {i: (np.cos(2 * np.pi * i / 3 + 0.5) - 1.3, np.sin(2 * np.pi * i / 3 + 0.5)) for i in range(3)}; pos2.update({i + 3: (np.cos(2 * np.pi * i / 3) + 1.3 + 0.3, np.sin(2 * np.pi * i / 3)) for i in range(3)})
for a_, g_, p_ in zip(ax, [C6, T2], [pos1, pos2]):
    nx.draw_networkx_edges(g_, p_, ax=a_); nx.draw_networkx_nodes(g_, p_, ax=a_, node_color='lightgray', edgecolors='k', node_size=220); a_.set_aspect('equal'); a_.axis('off')
ax[0].text(0.5, -0.12, '(a) hexagon $C_6$', transform=ax[0].transAxes, ha='center'); ax[1].text(0.5, -0.12, '(b) two triangles', transform=ax[1].transAxes, ha='center')
fig.tight_layout(); fs.save(fig, 'ch35_wl')

# ---- Q20 graph transformer
nm = 220; Pm_ = rng.random((nm, 2)); tri = Delaunay(Pm_); ed = set()
for s in tri.simplices:
    for a, b in ((0, 1), (1, 2), (0, 2)): ed.add(tuple(sorted((s[a], s[b]))))
Gm = nx.Graph(); Gm.add_nodes_from(range(nm)); Gm.add_edges_from(ed); Lm = nx.laplacian_matrix(Gm).toarray().astype(float); lm, Um = np.linalg.eigh(Lm); print('mesh lam2..5', lm[1:5])
fig, ax = plt.subplots(1, 4, figsize=(10.2, 2.7))
for a_, k, tt in zip(ax[:3], [1, 2, 4], ['(a)', '(b)', '(c)']):
    a_.tripcolor(Pm_[:, 0], Pm_[:, 1], tri.simplices, Um[:, k], cmap='coolwarm', shading='gouraud'); a_.set_aspect('equal'); a_.set_xlabel('$x$'); a_.set_ylabel('$y$'); a_.text(0.5, 1.03, tt + ' $u_{%d}$' % (k + 1), transform=a_.transAxes, ha='center')
Pg = nx.path_graph(30); Dg = dict(nx.all_pairs_shortest_path_length(Pg)); Dm = np.array([[Dg[i][j] for j in range(30)] for i in range(30)])
for beta, ls in zip([2.0, 0.5, 0.1, 0.0], fs.LS):
    S_ = np.exp(-beta * Dm); Att = S_ / S_.sum(1, keepdims=True); ax[3].plot(range(30), Att[10], ls, label='$\\beta=%.1f$' % beta); print('beta', beta, 'attention row 10 max', Att[10].max(), 'entropy', -(Att[10] * np.log(Att[10])).sum(), 'ln30', np.log(30))
ax[3].set_xlabel('node $j$'); ax[3].set_ylabel('attention weight $\\alpha_{10,j}$'); ax[3].legend(fontsize=8); ax[3].text(-0.3, 1.0, '(d)', transform=ax[3].transAxes)
fig.tight_layout(); fs.save(fig, 'ch35_gtrans', params=dict(nm=nm))
print('sign ambiguity: -u is also eigenvector:', np.allclose(Lm @ (-Um[:, 1]), lm[1] * (-Um[:, 1])))
