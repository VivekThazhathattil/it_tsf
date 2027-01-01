"""ch35 figures D: random graphs, graph entropies, Shannon capacity of C5, Gaussian Markov random fields."""
import sys, os, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, networkx as nx, scipy.sparse as sp, scipy.sparse.csgraph as cg
from scipy.optimize import minimize, brentq
from scipy.stats import poisson, binom
import figstyle as fs
import matplotlib.pyplot as plt
np.set_printoptions(precision=4, suppress=True, linewidth=150)
rng = np.random.default_rng(38)
def gnp(n, p):
    m = rng.binomial(n * (n - 1) // 2, p); 
    # sample m distinct pairs
    idx = rng.choice(n * (n - 1) // 2, m, replace=False); i = (np.floor((1 + np.sqrt(1 + 8 * idx)) / 2)).astype(int); j = idx - i * (i - 1) // 2
    bad = j >= i; 
    return sp.coo_matrix((np.ones(m), (i, j)), shape=(n, n)).tocsr()
def gnm_edges(n, m):
    i = rng.integers(0, n, m); j = rng.integers(0, n, m); k = i != j; return sp.coo_matrix((np.ones(k.sum()), (i[k], j[k])), shape=(n, n)).tocsr()

# ---- Q27 ER degree
n = 2000; c = 4.0; p = c / (n - 1); degs = []; tri = []; cl = []
for _ in range(20):
    G = nx.fast_gnp_random_graph(n, p, seed=int(rng.integers(1e9))); degs += [d for _, d in G.degree()]; tri.append(sum(nx.triangles(G).values()) / 3); cl.append(nx.transitivity(G))
degs = np.array(degs); print('mean deg', degs.mean(), 'var', degs.var(), 'theory mean', (n - 1) * p, 'var', (n - 1) * p * (1 - p)); print('triangles mean', np.mean(tri), 'theory C(n,3)p^3', n * (n - 1) * (n - 2) / 6 * p**3, 'c^3/6', c**3 / 6, 'transitivity', np.mean(cl), 'p', p)
print('max degree overall', degs.max(), 'frac isolated', np.mean(degs == 0), 'e^-c', np.exp(-c))
ks = np.arange(0, 15); h = np.bincount(degs, minlength=15)[:15] / len(degs)
fig, ax = plt.subplots(figsize=(5.0, 3.2)); ax.bar(ks - 0.2, h, 0.4, color='lightgray', edgecolor='k', label='simulation, 20 graphs, $n=2000$'); ax.plot(ks + 0.2, poisson.pmf(ks, c), 'ro', ms=4, label='Poisson, $\\mu=4$'); ax.plot(ks, binom.pmf(ks, n - 1, p), 'b+', ms=7, label='binomial$(n-1,p)$')
ax.set_xlabel('degree $k$'); ax.set_ylabel('fraction of nodes $P(k)$'); ax.legend(fontsize=8); fig.tight_layout(); fs.save(fig, 'ch35_erdeg')
print('max abs diff sim-poisson', np.abs(h - poisson.pmf(ks, c)).max())

# ---- Q28 giant component
def S_theory(c): return 0.0 if c <= 1 + 1e-6 else brentq(lambda S: S - (1 - np.exp(-c * S)), 1e-9, 1 - 1e-12)
print('S(1.1)', S_theory(1.1), 'S(2)', S_theory(2), 'S(3)', S_theory(3), 'small-eps 2*eps at c=1.1', 0.2)
cs = np.arange(0.2, 3.01, 0.1); n = 20000; S1 = []; S2 = []
for c in cs:
    a = []; b = []
    for _ in range(5):
        A = gnm_edges(n, int(round(c * n / 2))); nc, lab = cg.connected_components(A, directed=False); sz = np.sort(np.bincount(lab))[::-1]; a.append(sz[0] / n); b.append(sz[1] / n if len(sz) > 1 else 0)
    S1.append(np.mean(a)); S2.append(np.mean(b))
print('c', cs[[8, 10, 12, 20]], 'S sim', np.array(S1)[[8, 10, 12, 20]], 'theory', [S_theory(x) for x in cs[[8, 10, 12, 20]]])
nn = np.array([1000, 10000, 100000, 1000000]); Lc = []
for n_ in nn:
    v = []
    for _ in range(40 if n_ <= 100000 else 10):
        A = gnm_edges(n_, n_ // 2); nc, lab = cg.connected_components(A, directed=False); v.append(np.bincount(lab).max())
    Lc.append(np.mean(v))
Lc = np.array(Lc); print('critical largest comp', Lc, 'ratio to n^(2/3)', Lc / nn**(2 / 3), 'slope', np.polyfit(np.log(nn), np.log(Lc), 1)[0])
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.1)); cc = np.linspace(0.01, 3, 300)
ax[0].plot(cs, S1, 'ko', ms=3.5, label='largest component, simulation'); ax[0].plot(cc, [S_theory(x) for x in cc], 'r-', label='$S=1-\\mathrm{e}^{-cS}$'); ax[0].plot(cs, S2, 'b^', ms=3, label='second largest, simulation'); ax[0].axvline(1, color='gray', ls=':')
ax[0].set_xlabel('mean degree $c$'); ax[0].set_ylabel('fraction of nodes $S$'); ax[0].legend(fontsize=7, loc='upper left')
ax[1].loglog(nn, Lc, 'ko-', ms=4, label='$c=1$, simulation'); ax[1].loglog(nn, 1.0 * nn**(2 / 3) * Lc[0] / nn[0]**(2 / 3), 'r--', label='$\\propto n^{2/3}$'); ax[1].loglog(nn, nn * Lc[0] / nn[0], 'b:', label='$\\propto n$')
ax[1].set_ylim(50, 5e5); ax[1].set_xlabel('number of nodes $n$'); ax[1].set_ylabel('largest component size'); ax[1].legend(fontsize=8, loc='upper left')
ax[0].text(-0.2, 1.0, '(a)', transform=ax[0].transAxes); ax[1].text(-0.2, 1.0, '(b)', transform=ax[1].transAxes); fig.tight_layout(); fs.save(fig, 'ch35_giant')

# ---- Q29 connectivity threshold
n = 1000; xs = np.arange(-2, 5.1, 0.5); Pc = []; Pi = []; Ei = []; trials = 300
for x in xs:
    p = (np.log(n) + x) / n; conn = 0; noiso = 0; iso = []
    for _ in range(trials):
        A = gnp(n, p); A = A + A.T; dg = np.asarray(A.sum(1)).ravel(); ni = int((dg == 0).sum()); iso.append(ni); noiso += ni == 0
        conn += cg.connected_components(A, directed=False)[0] == 1
    Pc.append(conn / trials); Pi.append(noiso / trials); Ei.append(np.mean(iso)); print('x', x, 'P(conn)', Pc[-1], 'P(no iso)', Pi[-1], 'E iso', Ei[-1], 'theory', n * (1 - p)**(n - 1), np.exp(-x), 'exp(-e^-x)', np.exp(-np.exp(-x)))
fig, ax = plt.subplots(figsize=(5.0, 3.2)); xc = np.linspace(-2, 5, 200)
ax.plot(xs, Pc, 'ko', ms=4, label='connected, simulation'); ax.plot(xs, Pi, 'r+', ms=7, label='no isolated node, simulation'); ax.plot(xc, np.exp(-np.exp(-xc)), 'b--', label='$\\exp(-\\mathrm{e}^{-x})$')
ax.set_xlabel('$x$ in $p=(\\ln n+x)/n$, $n=1000$'); ax.set_ylabel('probability'); ax.legend(fontsize=8, loc='lower right'); fig.tight_layout(); fs.save(fig, 'ch35_connect')

# ---- Q30 von Neumann entropy
def vn(G):
    L = nx.laplacian_matrix(G).toarray().astype(float); w = np.linalg.eigvalsh(L) / np.trace(L); w = w[w > 1e-14]; return -(w * np.log(w)).sum()
ns = np.array([3, 4, 6, 10, 20, 40, 80]); fam = {'complete $K_n$': lambda n: nx.complete_graph(n), 'star': lambda n: nx.star_graph(n - 1), 'cycle': lambda n: nx.cycle_graph(n), 'path': lambda n: nx.path_graph(n), 'Erdos--Renyi, $c=6$': lambda n: nx.gnp_random_graph(n, min(1, 6 / n), seed=int(n))}
fig, ax = plt.subplots(figsize=(5.0, 3.2)); tab = {}
for (nm, f), ls in zip(fam.items(), ['k-o', 'r--s', 'b-.^', 'c:d', 'm-v']):
    v = [vn(f(int(n))) for n in ns]; tab[nm] = v; ax.plot(ns, v, ls, ms=4, label=nm); print(nm, np.round(v, 4))
ax.plot(ns, np.log(ns - 1), color='gray', lw=0.6, label='$\\ln(n-1)$'); ax.set_xscale('log'); ax.set_xlabel('number of nodes $n$'); ax.set_ylabel('von Neumann entropy $S$ (nats)'); ax.legend(fontsize=7, loc='lower right'); fig.tight_layout(); fs.save(fig, 'ch35_vnent')
print('K10 exact ln9', np.log(9), 'star n=10 vs formula', vn(nx.star_graph(9)))
w = np.linalg.eigvalsh(nx.laplacian_matrix(nx.star_graph(9)).toarray().astype(float)); print('star L eig', np.round(w, 4), 'trace', 18)
hb = lambda p: -p * np.log2(p) - (1 - p) * np.log2(1 - p); print('ER ensemble n=100 p=0.05 bits', 4950 * hb(0.05), 'of', 4950, 'h(0.05)', hb(0.05)); from scipy.special import gammaln
print('log2 C(4950,248)', (gammaln(4951) - gammaln(249) - gammaln(4703)) / np.log(2))

# ---- Q31 Korner entropy and Shannon capacity of C5
mx = [(0, 2), (0, 3), (1, 3), (1, 4), (2, 4)]; 
def Ixw(theta):
    Mx = np.zeros((5, 5)); Z = np.zeros((5, 5)); 
    for x in range(5):
        ws = [k for k, s in enumerate(mx) if x in s]; e = np.exp(theta[x * 2:x * 2 + 2]); pr = e / e.sum()
        for w_, pr_ in zip(ws, pr): Z[x, w_] = pr_ / 5
    pw = Z.sum(0); I = 0
    for x in range(5):
        for w_ in range(5):
            if Z[x, w_] > 0: I += Z[x, w_] * np.log2(Z[x, w_] / (0.2 * pw[w_]))
    return I
vals = [minimize(Ixw, rng.standard_normal(10), method='BFGS').fun for _ in range(10)]; print('Korner entropy C5 numeric', min(vals), 'half log2 5', 0.5 * np.log2(5), 'uniform choice', np.log2(5) - 1)
C5 = nx.cycle_graph(5); SP = nx.strong_product(C5, C5); cl = nx.complement(SP); mc = max(len(c) for c in nx.find_cliques(cl)); print('alpha(C5)', max(len(c) for c in nx.find_cliques(nx.complement(C5))), 'alpha(C5 x C5)', mc)
lamC = np.linalg.eigvalsh(nx.to_numpy_array(C5)); theta = 5 * (-lamC[0]) / (lamC[-1] - lamC[0]); print('C5 eig', lamC, 'Lovasz theta', theta, 'sqrt5', np.sqrt(5))
ind = max(nx.find_cliques(cl), key=len); print('independent set in C5xC5', sorted(ind))
fig, ax = plt.subplots(1, 2, figsize=(6.6, 3.0))
th_ = 2 * np.pi * np.arange(5) / 5 + np.pi / 2; pp = np.c_[np.cos(th_), np.sin(th_)]
for i in range(5): ax[0].plot(*zip(pp[i], pp[(i + 1) % 5]), 'k-'); 
for i, (a, b) in enumerate(pp): ax[0].plot(a, b, 'ko', mfc='lightgray', ms=14); ax[0].text(a, b, str(i), ha='center', va='center', fontsize=8)
ax[0].plot(*zip(pp[0], pp[2]), 'r--', lw=1.2); ax[0].set_aspect('equal'); ax[0].axis('off'); ax[0].text(0.5, -0.05, '(a) pentagon, independent pair $\\{0,2\\}$', transform=ax[0].transAxes, ha='center', fontsize=8)
gi, gj = np.meshgrid(range(5), range(5), indexing='ij'); ax[1].scatter(gi.ravel(), gj.ravel(), c='lightgray', s=60, edgecolors='k'); pts = np.array([[i, (2 * i) % 5] for i in range(5)]); ax[1].scatter(pts[:, 0], pts[:, 1], c='r', s=80, edgecolors='k')
ax[1].set_xlabel('symbol $x_1\\in\\{0,..,4\\}$'); ax[1].set_ylabel('symbol $x_2\\in\\{0,..,4\\}$'); ax[1].set_aspect('equal'); ax[1].text(-0.25, 1.0, '(b)', transform=ax[1].transAxes)
fig.tight_layout(); fs.save(fig, 'ch35_c5')
print('check pairwise distinguishable', all(((a[0] - b[0]) % 5 not in (0, 1, 4) or (a[1] - b[1]) % 5 not in (0, 1, 4)) for a, b in itertools.combinations(pts, 2)))

# ---- Q32 GMRF
npth = 60; Gp = nx.path_graph(npth); Lp = nx.laplacian_matrix(Gp).toarray().astype(float); tau = 0.1; Q = Lp + tau * np.eye(npth); Sg = np.linalg.inv(Q); kap = np.arccosh(1 + tau / 2); print('kappa', kap)
c0 = npth // 2; corr = np.array([Sg[c0, c0 + d] / np.sqrt(Sg[c0, c0] * Sg[c0 + d, c0 + d]) for d in range(0, 15)]); mi = -0.5 * np.log2(1 - corr[1:]**2)
print('corr', corr[:6], 'ratio corr(d+1)/corr(d)', corr[3:7] / corr[2:6], 'exp(-kappa)', np.exp(-kap)); print('MI bits d=1,2,5,10', mi[[0, 1, 4, 9]])
def cmi(S, A, B, C):
    d_ = lambda I: np.linalg.slogdet(S[np.ix_(I, I)])[1]; return 0.5 * (d_(A + C) + d_(B + C) - d_(C) - d_(A + B + C)) / np.log(2)
print('I(X_5; X_55) bits', cmi(Sg, [5], [55], []), 'I(X_5;X_55 | X_30)', cmi(Sg, [5], [55], [30]), 'I(X_5;X_55 | X_30, but also 29..)')
print('adjacent partial corr from precision', -Q[0, 1] / np.sqrt(Q[0, 0] * Q[1, 1]), 'zero non-neighbour', Q[0, 5])
Pt = rng.random((60, 2)); tr = cKD = None
from scipy.spatial import cKDTree
dd, ii = cKDTree(Pt).query(Pt, 4); Gs = nx.Graph(); [Gs.add_edge(i, j) for i in range(60) for j in ii[i, 1:]]; Gs = Gs.subgraph(max(nx.connected_components(Gs), key=len)).copy(); Gs = nx.convert_node_labels_to_integers(Gs)
Ls = nx.laplacian_matrix(Gs).toarray().astype(float); Lps = np.linalg.pinv(Ls); w, U = np.linalg.eigh(Ls); nn_ = len(Ls); zs = rng.standard_normal((200000, nn_ - 1)); Xs = zs @ (U[:, 1:] / np.sqrt(w[1:])).T
pairs = [tuple(rng.choice(nn_, 2, replace=False)) for _ in range(25)]; Rr = []; Vv = []
for i, j in pairs: Rr.append(Lps[i, i] + Lps[j, j] - 2 * Lps[i, j]); Vv.append(np.var(Xs[:, i] - Xs[:, j]))
Rr = np.array(Rr); Vv = np.array(Vv); print('nodes', nn_, 'max rel err MC var vs Reff', np.max(np.abs(Vv / Rr - 1)), 'mean', np.mean(np.abs(Vv / Rr - 1)))
fig, ax = plt.subplots(1, 3, figsize=(9.6, 2.9)); dsx = np.arange(1, 15)
ax[0].semilogy(dsx, np.abs(corr[1:]), 'ko', ms=4, label='correlation $\\rho$'); ax[0].semilogy(dsx, np.exp(-kap * dsx) * np.abs(corr[1]) / np.exp(-kap), 'r--', label='$\\mathrm{e}^{-\\kappa d}$'); ax[0].semilogy(dsx, mi, 'bs', ms=4, label='$I(X_i;X_{i+d})$ (bits)')
ax[0].set_xlabel('graph distance $d$'); ax[0].set_ylabel('$\\rho$ and $I$ (bits)'); ax[0].legend(fontsize=7)
ax[1].plot([0, Rr.max()], [0, Rr.max()], 'r--', label='$y=x$'); ax[1].plot(Rr, Vv, 'ko', ms=4, label='25 node pairs'); ax[1].set_xlabel('effective resistance $R_{\\rm eff}(i,j)$'); ax[1].set_ylabel('sample variance of $x_i-x_j$'); ax[1].legend(fontsize=8)
im = ax[2].imshow(np.log10(np.abs(Q[:12, :12]) + 1e-3), cmap='Greys'); ax[2].set_xlabel('node $j$'); ax[2].set_ylabel('node $i$'); ax[2].text(0.5, 1.03, 'precision $Q$ (log scale)', transform=ax[2].transAxes, ha='center', fontsize=8)
for a_, tt in zip(ax, ['(a)', '(b)', '(c)']): a_.text(-0.22, 1.0, tt, transform=a_.transAxes)
fig.tight_layout(); fs.save(fig, 'ch35_gmrf', params=dict(tau=tau))
