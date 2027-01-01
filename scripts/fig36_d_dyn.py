"""ch36 part D: percolation, SIS/SIR thresholds, master stability function, consensus, Watts cascades."""
import numpy as np, networkx as nx, sys, os, scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from scipy.stats import poisson
from scipy.optimize import brentq
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
rng = np.random.default_rng(21)
def giant(A, keep):
    B = A[keep][:, keep]; nc, lab = connected_components(B, directed=False); return np.bincount(lab).max() if len(lab) else 0
# ---- percolation
N = 20000
nets = {'ER': nx.gnm_random_graph(N, 2 * N, seed=1), 'BA': nx.barabasi_albert_graph(N, 2, seed=1)}
fs_ = np.linspace(0, 0.98, 50); out = {}
for name, G in nets.items():
    A = nx.to_scipy_sparse_array(G, format='csr'); d = np.asarray(A.sum(1)).ravel(); k1, k2 = d.mean(), (d ** 2).mean(); kap = k2 / k1
    print('%s: <k>=%.3f <k^2>=%.2f kappa=%.2f; Molloy-Reed random f_c = 1-1/(kappa-1) = %.4f' % (name, k1, k2, kap, 1 - 1 / (kap - 1)))
    rnd = rng.permutation(N); tgt = np.argsort(-d, kind='stable')
    for lab_, order in (('random', rnd), ('targeted', tgt)):
        S = []
        for f in fs_:
            keep = np.ones(N, bool); keep[order[:int(f * N)]] = False; S.append(giant(A, keep) / N)
        out[(name, lab_)] = np.array(S)
# ER theory
def er_S(f, z=4.0):
    zz = z * (1 - f); u = brentq(lambda u: u - 1 + np.exp(-zz * u), 1e-9, 1) if zz > 1 else 0.0
    return (1 - f) * u
th = np.array([er_S(f) for f in fs_])
fig, ax = plt.subplots(figsize=(5.2, 3.3))
ax.plot(fs_, out[('ER', 'random')], 'k-', label='ER, random failure'); ax.plot(fs_, out[('ER', 'targeted')], 'k--', label='ER, targeted attack')
ax.plot(fs_, out[('BA', 'random')], 'r-', label='BA, random failure'); ax.plot(fs_, out[('BA', 'targeted')], 'r--', label='BA, targeted attack'); ax.plot(fs_, th, 'b:', label='ER theory, random')
ax.set_xlabel('fraction of nodes removed $f$'); ax.set_ylabel('giant component fraction $S/N$'); ax.legend(loc='upper right', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch36_percolation', params=dict(N=N))
for nm_, key in (('ER', 'targeted'), ('BA', 'targeted'), ('ER', 'random'), ('BA', 'random')):
    S = out[(nm_, key)]; i = np.argmax(S < 0.01); print(nm_, key, 'S<1%% first at f=%.2f; S at f=0.2: %.3f' % (fs_[i] if (S < 0.01).any() else np.nan, S[np.argmin(abs(fs_ - 0.2))]))
# ---- SIS (NIMFA + stochastic) and SIR final size
def nimfa(A, tau, T=300, dt=0.05):
    x = np.full(A.shape[0], 0.2)
    for _ in range(int(T / dt)): x = x + dt * (-x + tau * (1 - x) * (A @ x))
    return x.mean()
def sis_sim(A, tau, steps=4000, dt=0.1):
    n = A.shape[0]; x = rng.random(n) < 0.3; tot = []
    for t in range(steps):
        ninf = A @ x; pinf = 1 - (1 - tau * dt) ** ninf; new = (~x) & (rng.random(n) < pinf); rec = x & (rng.random(n) < dt)
        x = (x | new) & ~rec
        if t > steps * 0.6: tot.append(x.mean())
    return np.mean(tot)
Ner = nx.to_scipy_sparse_array(nx.gnm_random_graph(1500, 4500, seed=3), format='csr').astype(float); Aba = nx.to_scipy_sparse_array(nx.barabasi_albert_graph(1500, 3, seed=3), format='csr').astype(float)
l_er = sp.linalg.eigsh(Ner, k=1, which='LA')[0][0]; l_ba = sp.linalg.eigsh(Aba, k=1, which='LA')[0][0]
print('SIS: ER lambda1=%.3f (1/l1=%.4f; 1/<k>=%.4f);  BA lambda1=%.3f (1/l1=%.4f; 1/<k>=%.4f, sqrt(kmax)=%.2f)' % (l_er, 1 / l_er, 1 / 6, l_ba, 1 / l_ba, 1 / 6, np.sqrt(np.asarray(Aba.sum(1)).max())))
taus = np.linspace(0.02, 0.4, 20); ne, nb, se = [], [], []
for t in taus: ne.append(nimfa(Ner, t)); nb.append(nimfa(Aba, t)); se.append(sis_sim(Ner, t))
for t, a, b, c in zip(taus, ne, nb, se): print('  tau=%.3f NIMFA ER %.3f BA %.3f  stochastic ER %.3f' % (t, a, b, c))
# SIR via bond percolation on ER <k>=4
Ns = 30000; Gs = nx.gnm_random_graph(Ns, 2 * Ns, seed=5); ed = np.array(Gs.edges()); Ts = np.linspace(0.05, 0.8, 16); fin = []
for T in Ts:
    keep = rng.random(len(ed)) < T; B = sp.coo_matrix((np.ones(keep.sum()), (ed[keep, 0], ed[keep, 1])), shape=(Ns, Ns)); nc, lab = connected_components(B, directed=False); fin.append(np.bincount(lab).max() / Ns)
def sir_th(T, z=4.0):
    if z * T <= 1: return 0.0
    return brentq(lambda s: s - 1 + np.exp(-z * T * s), 1e-9, 1)
fig, ax0 = plt.subplots(figsize=(5.2, 3.3))
ax0.plot(taus, ne, 'k-', label='NIMFA, ER'); ax0.plot(taus, nb, 'r--', label='NIMFA, BA'); ax0.plot(taus, se, 'bo', ms=3, label='stochastic SIS, ER')
ax0.axvline(1 / l_er, color='k', ls=':'); ax0.axvline(1 / l_ba, color='r', ls=':'); ax0.set_xlabel('effective infection rate $\\tau=\\beta/\\delta$'); ax0.set_ylabel('stationary infected fraction'); ax0.legend(loc='upper left', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch36_sis', params=dict(N=1500))
fig, ax1 = plt.subplots(figsize=(5.2, 3.3))
ax1.plot(Ts, fin, 'ko', ms=3, label='simulated, $N=30000$'); Tt = np.linspace(0.05, 0.8, 200); ax1.plot(Tt, [sir_th(t) for t in Tt], 'r-', label='$S=1-e^{-\\langle k\\rangle TS}$'); ax1.axvline(0.25, color='b', ls=':')
ax1.set_xlabel('transmissibility $T$'); ax1.set_ylabel('final outbreak fraction $S$'); ax1.legend(loc='upper left', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch36_sir', params=dict(N=Ns))
for T, f in zip(Ts, fin): print('  SIR T=%.2f sim %.4f theory %.4f' % (T, f, sir_th(T)))
# ---- master stability function (Rossler, x-coupling)
a_, b_, c_ = 0.2, 0.2, 7.0
alphas = np.linspace(0, 6, 121)
def rhs(y):
    x, yy, z = y[:3]; d = y[3:].reshape(-1, 3)
    dx = np.array([-yy - z, x + a_ * yy, b_ + z * (x - c_)])
    dd = np.stack([-d[:, 1] - d[:, 2] - alphas * d[:, 0], d[:, 0] + a_ * d[:, 1], z * d[:, 0] + (x - c_) * d[:, 2]], 1)
    return np.concatenate([dx, dd.ravel()])
y = np.concatenate([[1., 1., 1.], rng.normal(size=3 * len(alphas))]); dt = 0.01
for _ in range(20000): 
    k1 = rhs(y); k2 = rhs(y + dt / 2 * k1); k3 = rhs(y + dt / 2 * k2); k4 = rhs(y + dt * k3); y = y + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
y[3:] = rng.normal(size=3 * len(alphas)); acc = np.zeros(len(alphas)); nren = 0
for it in range(300000):
    k1 = rhs(y); k2 = rhs(y + dt / 2 * k1); k3 = rhs(y + dt / 2 * k2); k4 = rhs(y + dt * k3); y = y + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    if it % 20 == 19:
        d = y[3:].reshape(-1, 3); nr = np.linalg.norm(d, axis=1); acc += np.log(nr); d /= nr[:, None]; y[3:] = d.ravel()
lam = acc / (300000 * dt)
neg = lam < 0; i1 = np.argmax(neg); i2 = len(neg) - 1 - np.argmax(neg[::-1])
al1 = np.interp(0, [lam[i1 - 1], lam[i1]][::-1] if False else [lam[i1], lam[i1 - 1]], [alphas[i1], alphas[i1 - 1]]); al2 = np.interp(0, [lam[i2 + 1], lam[i2]], [alphas[i2 + 1], alphas[i2]])
print('MSF Rossler: Lambda(0)=%.4f (largest LE of Rossler, a=b=0.2,c=7: ~0.07-0.08), stable window alpha in (%.3f, %.3f), ratio alpha2/alpha1=%.2f, min Lambda=%.3f' % (lam[0], al1, al2, al2 / al1, lam.min()))
# network Laplacian spectra, N=40
Nn = 40; gens = {'ring (k=4)': nx.watts_strogatz_graph(Nn, 4, 0, seed=1), 'small world': nx.connected_watts_strogatz_graph(Nn, 4, 0.2, seed=2), 'random': nx.connected_watts_strogatz_graph(Nn, 4, 1.0, seed=2), 'BA': nx.barabasi_albert_graph(Nn, 2, seed=2), 'star': nx.star_graph(Nn - 1), 'complete': nx.complete_graph(Nn)}
rat = {}
for nm_, G in gens.items():
    ev = np.sort(np.linalg.eigvalsh(nx.laplacian_matrix(G).toarray().astype(float))); rat[nm_] = (ev[1], ev[-1], ev[-1] / ev[1]); print('  %-12s gamma2=%.3f gammaN=%.3f ratio=%.2f  sync window sigma in (%.3f, %.3f)' % (nm_, ev[1], ev[-1], ev[-1] / ev[1], al1 / ev[1], al2 / ev[-1]))
# direct check on small-world network
G = gens['random']; L = nx.laplacian_matrix(G).toarray().astype(float); g2, gN = rat['random'][0], rat['random'][1]
def sync_run(sig, T=60, dt=0.005):
    X = rng.normal(size=(Nn, 3)) * 0.5 + np.array([1, 1, 1.]); errs = []
    def f(X): return np.stack([-X[:, 1] - X[:, 2], X[:, 0] + a_ * X[:, 1], b_ + X[:, 2] * (X[:, 0] - c_)], 1) - sig * np.stack([L @ X[:, 0], 0 * X[:, 0], 0 * X[:, 0]], 1)
    for i in range(int(T / dt)):
        k1 = f(X); k2 = f(X + dt / 2 * k1); k3 = f(X + dt / 2 * k2); k4 = f(X + dt * k3); X = X + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        if i % 50 == 0: errs.append(np.sqrt(np.mean((X - X.mean(0)) ** 2)))
    return np.array(errs)
mid = np.sqrt(al1 / g2 * al2 / gN); sigs = (0.5 * al1 / g2, mid, 2 * al2 / gN)
runs = [sync_run(s) for s in sigs]
for s, r in zip(sigs, runs): print('  sigma=%.3f  sync error at t=0: %.2f  at t=60: %.2e' % (s, r[0], r[-1]))
fig, ax = plt.subplots(1, 3, figsize=(9.0, 2.9))
ax[0].plot(alphas, lam, 'k-'); ax[0].axhline(0, color='0.5', lw=0.6); ax[0].axvspan(al1, al2, color='c', alpha=0.25); ax[0].set_xlabel('$\\alpha=\\sigma\\gamma_k$'); ax[0].set_ylabel('$\\Lambda(\\alpha)$')
names = list(rat); ax[1].bar(range(len(names)), [rat[n][2] for n in names], color='0.6'); ax[1].axhline(al2 / al1, color='r', ls='--'); ax[1].set_xticks(range(len(names))); ax[1].set_xticklabels(names, rotation=35, ha='right', fontsize=8); ax[1].set_yscale('log'); ax[1].set_ylabel('$\\gamma_N/\\gamma_2$')
for r, c, ls, lab in zip(runs, 'rbk', ('--', '-', '-.'), ('$\\sigma$ too small', '$\\sigma$ inside window', '$\\sigma$ too large')): ax[2].semilogy(np.arange(len(r)) * 50 * 0.005, r, c + ls, label=lab)
ax[2].set_xlabel('time $t$'); ax[2].set_ylabel('synchronisation error'); ax[2].legend(loc='lower left', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch36_msf', params=dict(a=a_, b=b_, c=c_, N=Nn))
# ---- consensus
Nc = 50; cg = {'path': nx.path_graph(Nc), 'ring': nx.cycle_graph(Nc), 'small world': nx.connected_watts_strogatz_graph(Nc, 4, 0.1, seed=4), 'complete': nx.complete_graph(Nc)}
x0 = rng.normal(size=Nc); fig, ax = plt.subplots(figsize=(5.2, 3.3)); tt = np.logspace(-2.5, 3.2, 600)
for (nm_, G), c, ls in zip(cg.items(), 'krbg', ('-', '--', '-.', ':')):
    ev, V = np.linalg.eigh(nx.laplacian_matrix(G).toarray().astype(float)); co = V.T @ x0; dis = np.sqrt(((co[None, 1:] * np.exp(-np.outer(tt, ev[1:]))) ** 2).sum(1)) / np.sqrt((co[1:] ** 2).sum())
    ax.semilogy(tt, dis, c + ls, label='%s, $\\lambda_2=%.4f$' % (nm_, ev[1])); print('consensus', nm_, 'lambda2=%.5f time to 1%%: %.1f (ln100/lambda2=%.1f)' % (ev[1], tt[np.argmax(dis < 0.01)] if (dis < 0.01).any() else np.nan, np.log(100) / ev[1]))
print('ring formula 2(1-cos(2pi/N))=%.5f, path 2(1-cos(pi/N))=%.5f' % (2 * (1 - np.cos(2 * np.pi / Nc)), 2 * (1 - np.cos(np.pi / Nc))))
ax.set_xscale('log'); ax.set_xlabel('time $t$'); ax.set_ylabel('disagreement (relative)'); ax.set_ylim(1e-4, 2); ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.2), ncol=2, fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch36_consensus')
# ---- Watts cascades
Nw, phi = 10000, 0.18; zs = np.array([0.5, 1, 1.5, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12]); mean_f, frac_big = [], []
for z in zs:
    G = nx.gnm_random_graph(Nw, int(z * Nw / 2), seed=int(z * 10)); adj = [list(G[v]) for v in range(Nw)]; deg = np.array([len(a) for a in adj]); sizes = []
    for _ in range(150):
        s = rng.integers(Nw); act = np.zeros(Nw, bool); cnt = np.zeros(Nw, int); act[s] = True; q = [s]
        while q:
            u = q.pop()
            for v in adj[u]:
                cnt[v] += 1
                if not act[v] and cnt[v] >= phi * deg[v]: act[v] = True; q.append(v)
        sizes.append(act.mean())
    sizes = np.array(sizes); mean_f.append(sizes.mean()); frac_big.append((sizes > 0.05).mean())
def cond(z): kk = np.arange(1, 6); return np.sum(kk * (kk - 1) * poisson.pmf(kk, z)) - z
zg = np.linspace(0.2, 14, 2000); cv = np.array([cond(z) for z in zg]); win = zg[cv > 0]
print('Watts phi=0.18: theory cascade window z in (%.2f, %.2f)' % (win.min(), win.max()))
for z, a, b in zip(zs, mean_f, frac_big): print('  z=%.1f mean final fraction %.3f, share of seeds with cascade>5%%: %.2f' % (z, a, b))
fig, ax = plt.subplots(figsize=(5.2, 3.3)); ax.plot(zs, frac_big, 'ro-', ms=3, label='share of seeds with cascade $>5\\%$'); ax.plot(zs, mean_f, 'ks--', ms=3, label='mean final active fraction')
ax.axvspan(win.min(), win.max(), color='c', alpha=0.2); ax.set_xlabel('mean degree $z$'); ax.set_ylabel('cascade measure'); ax.legend(loc='upper right', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch36_cascade', params=dict(phi=phi, N=Nw))
