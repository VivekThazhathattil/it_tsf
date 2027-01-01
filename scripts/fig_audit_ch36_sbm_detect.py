"""ch36 audit: SBM detectability with the correct threshold (a-b)^2=2(a+b), i.e. a-b=4 for mean degree 4 (old figure used 5.66)."""
import numpy as np, networkx as nx, sys, os, scipy.sparse as sp, scipy.sparse.linalg as sla
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
from networkx.algorithms.community import louvain_communities
from sklearn.metrics import normalized_mutual_info_score as nmi
rng = np.random.default_rng(11)
def sbm2(n, a, b):
    z = np.repeat([0, 1], n // 2); iu = np.triu_indices(n, 1); same = z[iu[0]] == z[iu[1]]
    p = np.where(same, a / n, b / n); m = rng.random(len(p)) < p
    A = sp.coo_matrix((np.ones(m.sum()), (iu[0][m], iu[1][m])), shape=(n, n)); A = (A + A.T).tocsr(); return A, z
def ovl(pred, z):
    acc = (pred == z).mean(); return 2 * max(acc, 1 - acc) - 1
n, S, reps = 2000, 8.0, 6; ds = np.linspace(0, 7.5, 16); R = {k: [] for k in ('bh', 'adj', 'lou')}; c = S / 2
for dlt in ds:
    a, b = (S + dlt) / 2, (S - dlt) / 2; o = {k: [] for k in R}
    for _ in range(reps):
        A, z = sbm2(n, a, b); d = np.asarray(A.sum(1)).ravel(); r = np.sqrt(c)
        H = (r * r - 1) * sp.identity(n) - r * A + sp.diags(d); w, v = sla.eigsh(H, k=3, which='SA'); o_ = np.argsort(w); o['bh'].append(ovl(v[:, o_[1]] > 0, z))
        w, v = sla.eigsh(A, k=2, which='LA'); o_ = np.argsort(w); o['adj'].append(ovl(v[:, o_[0]] > 0, z))
        G = nx.from_scipy_sparse_array(A); cm = louvain_communities(G, seed=1); lab = np.zeros(n, int)
        for i, s_ in enumerate(cm): lab[list(s_)] = i
        o['lou'].append(nmi(z, lab))
    for k in R: R[k].append(np.mean(o[k]))
thr = np.sqrt(2 * S); print('threshold a-b = %.2f' % thr)
for dlt, x, y, zz in zip(ds, R['bh'], R['adj'], R['lou']): print('  a-b=%.1f BetheHess=%.3f adjacency=%.3f LouvainNMI=%.3f' % (dlt, x, y, zz))
fig, ax = plt.subplots(figsize=(5.2, 3.3))
ax.plot(ds, R['bh'], 'k-o', ms=3, label='Bethe--Hessian eigenvector'); ax.plot(ds, R['adj'], 'r--s', ms=3, label='adjacency eigenvector'); ax.plot(ds, R['lou'], 'b-.^', ms=3, label='Louvain (NMI)')
ax.axvline(thr, color='g', ls=':'); ax.set_xticks([0, 2, thr, 6, 7.5]); ax.set_xticklabels(['0', '2', '4', '6', '7.5'])
ax.set_xlabel('$a-b$ (mean degree $4$ fixed)'); ax.set_ylabel('overlap with planted groups'); ax.legend(loc='upper left', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch36_audit_sbm_detect', params=dict(n=n, avg_degree=c, reps=reps, threshold=thr, script='scripts/fig_audit_ch36_sbm_detect.py'))
