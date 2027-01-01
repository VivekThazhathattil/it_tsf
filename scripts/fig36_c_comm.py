"""ch36 part C: modularity resolution limit, SBM detectability, map equation."""
import numpy as np, networkx as nx, sys, os, scipy.sparse as sp, scipy.sparse.linalg as sla
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
from networkx.algorithms.community import modularity, louvain_communities
from sklearn.metrics import normalized_mutual_info_score as nmi
rng = np.random.default_rng(11)
# ---- ring of K5 cliques
def ring(n, s=5):
    G = nx.Graph()
    for c in range(n):
        G.add_edges_from((c * s + i, c * s + j) for i in range(s) for j in range(i + 1, s)); G.add_edge(c * s + s - 1, ((c + 1) % n) * s)
    return G
ns = np.arange(4, 61, 2); Qi, Qp, nL, nL2 = [], [], [], []
for n in ns:
    G = ring(n); ind = [set(range(c * 5, c * 5 + 5)) for c in range(n)]
    pr = [ind[2 * c] | ind[2 * c + 1] for c in range(n // 2)] if n % 2 == 0 else None
    Qi.append(modularity(G, ind)); Qp.append(modularity(G, pr))
    nL.append(np.mean([len(louvain_communities(G, seed=s)) for s in range(10)])); nL2.append(np.mean([len(louvain_communities(G, seed=s, resolution=3.0)) for s in range(10)]))
for n in (10, 20, 22, 24, 30): i = list(ns).index(n) if n in ns else None; 
for n, qi, qp, l1, l2 in zip(ns, Qi, Qp, nL, nL2):
    if n in (10, 20, 22, 24, 30, 60): print('ring n=%d Q_ind=%.4f (10/11-1/n=%.4f) Q_pairs=%.4f (21/22-2/n=%.4f) Louvain gamma=1: %.1f communities, gamma=3: %.1f' % (n, qi, 10 / 11 - 1 / n, qp, 21 / 22 - 2 / n, l1, l2))
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.1))
ax[0].plot(ns, Qi, 'k-o', ms=3, label='each clique a module'); ax[0].plot(ns, Qp, 'r--s', ms=3, label='cliques merged in pairs'); ax[0].axvline(22, color='b', ls=':')
ax[0].set_xlabel('number of cliques $n$ in the ring'); ax[0].set_ylabel('modularity $Q$'); ax[0].legend(loc='lower right', fontsize=8)
ax[1].plot(ns, ns, 'k:', label='true number of cliques'); ax[1].plot(ns, nL, 'r-o', ms=3, label='Louvain, $\\gamma=1$'); ax[1].plot(ns, nL2, 'b--s', ms=3, label='Louvain, $\\gamma=3$')
ax[1].set_xlabel('number of cliques $n$ in the ring'); ax[1].set_ylabel('communities found'); ax[1].legend(loc='upper left', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch36_resolution', params=dict(clique=5))
# ---- SBM detectability
def sbm2(n, a, b):
    z = np.repeat([0, 1], n // 2); iu = np.triu_indices(n, 1); same = z[iu[0]] == z[iu[1]]
    p = np.where(same, a / n, b / n); m = rng.random(len(p)) < p
    A = sp.coo_matrix((np.ones(m.sum()), (iu[0][m], iu[1][m])), shape=(n, n)); A = (A + A.T).tocsr(); return A, z
def ovl(pred, z):
    acc = (pred == z).mean(); return 2 * max(acc, 1 - acc) - 1
n, S, reps = 2000, 8.0, 6; ds = np.linspace(0, 7.5, 16); R = {k: [] for k in ('bh', 'adj', 'lou')}; Qer = []
c = S / 2
for dlt in ds:
    a, b = (S + dlt) / 2, (S - dlt) / 2; o = {k: [] for k in R}
    for _ in range(reps):
        A, z = sbm2(n, a, b); d = np.asarray(A.sum(1)).ravel(); r = np.sqrt(c)
        H = (r * r - 1) * sp.identity(n) - r * A + sp.diags(d); w, v = sla.eigsh(H, k=3, which='SA'); o_ = np.argsort(w); o['bh'].append(ovl(v[:, o_[1]] > 0, z))
        w, v = sla.eigsh(A, k=2, which='LA'); o_ = np.argsort(w); o['adj'].append(ovl(v[:, o_[0]] > 0, z))
        G = nx.from_scipy_sparse_array(A); cm = louvain_communities(G, seed=1); lab = np.zeros(n, int)
        for i, s_ in enumerate(cm): lab[list(s_)] = i
        # best two-group merge is expensive; use majority-label overlap measure: NMI
        o['lou'].append(nmi(z, lab))
        if dlt == 0: Qer.append(modularity(G, cm))
    for k in R: R[k].append(np.mean(o[k]))
print('SBM threshold (a-b)=2*sqrt(a+b)=%.2f; Louvain modularity on pure ER (a=b=4): %.3f' % (2 * np.sqrt(S), np.mean(Qer)))
for dlt, x, y, zz in zip(ds, R['bh'], R['adj'], R['lou']): print('  a-b=%.1f overlap BetheHess=%.3f adjacency=%.3f  Louvain NMI=%.3f' % (dlt, x, y, zz))
fig, ax = plt.subplots(figsize=(5.2, 3.3))
ax.plot(ds, R['bh'], 'k-o', ms=3, label='Bethe--Hessian eigenvector'); ax.plot(ds, R['adj'], 'r--s', ms=3, label='adjacency eigenvector'); ax.plot(ds, R['lou'], 'b-.^', ms=3, label='Louvain (NMI)')
ax.axvline(2 * np.sqrt(S), color='g', ls=':'); ax.set_xlabel('$a-b$ (average degree $4$ fixed)'); ax.set_ylabel('overlap with planted groups'); ax.legend(loc='upper left', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch36_sbm_detect', params=dict(n=n, avg_degree=c, reps=reps))
# ---- map equation
def mapeq(G, part):
    deg = dict(G.degree()); m2 = 2 * G.number_of_edges(); p = {v: deg[v] / m2 for v in G}; mod = {}
    for i, S_ in enumerate(part):
        for v in S_: mod[v] = i
    q = np.zeros(len(part)); pi = np.zeros(len(part))
    for v in G: pi[mod[v]] += p[v]
    for u, v in G.edges():
        if mod[u] != mod[v]: q[mod[u]] += 1 / m2; q[mod[v]] += 1 / m2
    L2 = lambda x: np.sum(x[x > 0] * np.log2(x[x > 0]))
    Q = q.sum(); ph = np.array(list(p.values()))
    return (Q * np.log2(Q) if Q > 0 else 0) - 2 * L2(q) - L2(ph) + L2(q + pi)
def onemod(G): m2 = 2 * G.number_of_edges(); p = np.array([d / m2 for _, d in G.degree()]); return -np.sum(p * np.log2(p))
Gk = nx.karate_club_graph(); fac = [{i for i in Gk if Gk.nodes[i]['club'] == 'Mr. Hi'}, {i for i in Gk if Gk.nodes[i]['club'] != 'Mr. Hi'}]
lk = louvain_communities(Gk, seed=2)
print('karate: one module L=%.3f bits; two factions L=%.3f (Q=%.3f); Louvain %d modules L=%.3f (Q=%.3f)' % (onemod(Gk), mapeq(Gk, fac), modularity(Gk, fac), len(lk), mapeq(Gk, lk), modularity(Gk, lk)))
mus = np.linspace(0, 0.8, 17); L1, Lt, Lf, nm = [], [], [], []
def planted(mu, ng=4, sz=50, k=10):
    z = np.repeat(np.arange(ng), sz); n_ = ng * sz; pin = k * (1 - mu) / (sz - 1); pout = k * mu / (n_ - sz); G = nx.Graph(); G.add_nodes_from(range(n_))
    iu = np.triu_indices(n_, 1); pr = np.where(z[iu[0]] == z[iu[1]], pin, pout); mk = rng.random(len(pr)) < pr; G.add_edges_from(zip(iu[0][mk], iu[1][mk])); G.remove_nodes_from(list(nx.isolates(G))); return G, z
for mu in mus:
    a, b, cc, k_ = [], [], [], []
    for _ in range(4):
        G, z = planted(mu); tr = [set(np.where(z == g)[0]) & set(G) for g in range(4)]; lv = louvain_communities(G, seed=0)
        a.append(onemod(G)); b.append(mapeq(G, tr)); 
        cc.append(min(onemod(G), mapeq(G, lv))); k_.append(len(lv))
    L1.append(np.mean(a)); Lt.append(np.mean(b)); Lf.append(np.mean(cc)); nm.append(np.mean(k_))
for mu, x, y, zz, kk in zip(mus, L1, Lt, Lf, nm):
    if abs(mu * 10 - round(mu * 10)) < 1e-9 or True: print('  mu=%.2f one-module %.3f  planted partition %.3f  Louvain %.3f (modules %.1f)' % (mu, x, y, zz, kk))
fig, ax = plt.subplots(figsize=(5.2, 3.3))
ax.plot(mus, L1, 'k-o', ms=3, label='one module'); ax.plot(mus, Lt, 'r--s', ms=3, label='planted 4 modules'); ax.plot(mus, Lf, 'b-.^', ms=3, label='best of one module and Louvain')
ax.set_xlabel('mixing fraction $\\mu$ (share of edges leaving a group)'); ax.set_ylabel('description length $L$ (bits per step)'); ax.legend(loc='lower right', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch36_mapequation', params=dict(groups=4, size=50, degree=10))
