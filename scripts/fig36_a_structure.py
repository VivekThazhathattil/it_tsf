"""ch36 part A: degree distributions, power-law fitting, small world, assortativity, configuration model."""
import numpy as np, networkx as nx, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
from scipy import optimize, stats
rng = np.random.default_rng(36)
# ---- 1. BA degree distribution
N, m = 20000, 3
G = nx.barabasi_albert_graph(N, m, seed=1)
deg = np.array([d for _, d in G.degree()])
ks = np.arange(m, deg.max() + 1)
ccdf = np.array([(deg >= k).mean() for k in ks])
pk_th = 2 * m * (m + 1) / (ks * (ks + 1) * (ks + 2))
ccdf_th = m * (m + 1) / (ks * (ks + 1.0))  # telescoping tail sum of exact p_k
Ger = nx.gnm_random_graph(N, G.number_of_edges(), seed=2)
dg = np.array([d for _, d in Ger.degree()])
cg = np.array([(dg >= k).mean() for k in ks])
print('BA: <k>=%.3f kmax=%d  kmax_theory~m*sqrt(N)=%.0f  ER kmax=%d' % (deg.mean(), deg.max(), m * np.sqrt(N), dg.max()))
print('BA: P(k>=10) sim=%.4f theory (m/k)^2=%.4f exact=%.4f' % ((deg >= 10).mean(), (m / 10) ** 2, ccdf_th[10 - m]))
# MLE exponent of BA tail (kmin=10), discrete approx
t = deg[deg >= 10]; print('BA MLE gamma (kmin=10, discrete approx)=%.3f' % (1 + len(t) / np.sum(np.log(t / (10 - 0.5)))))
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.1))
ax[0].loglog(ks, ccdf, 'k.', ms=3, label='BA simulation, $N=20000$, $m=3$')
ax[0].loglog(ks, ccdf_th, 'r-', label='exact $m(m+1)/[k(k+1)]$')
ax[0].loglog(ks, (m / ks) ** 2, 'b--', label='$(m/k)^2$')
ax[0].loglog(ks[ks <= 30], cg[ks <= 30], 'g:', label='ER, same $N,\\langle k\\rangle$')
ax[0].set_xlabel('degree $k$'); ax[0].set_ylabel('$P(\\mathrm{degree}\\geq k)$'); ax[0].legend(loc='upper right', fontsize=7.5); ax[0].set_ylim(1e-5, 30); ax[0].set_xlim(2.5, 600)
# growth of a node degree vs sqrt(t): ensemble mean over 60 runs
Ng = 4000; births = (5, 50, 500); nrun = 60; traj = {i: np.zeros(Ng) for i in births}
for run in range(nrun):
    rep = list(range(m + 1)) * m; dgr = np.zeros(Ng, int); dgr[:m + 1] = m
    for new in range(m + 1, Ng):
        tg = set()
        while len(tg) < m: tg.add(rep[rng.integers(len(rep))])
        for v in tg: rep.append(v); rep.append(new); dgr[v] += 1
        dgr[new] = m
        for i in births: traj[i][new] += dgr[i]
for i, c in zip(births, 'rbg'):
    tt = np.arange(i, Ng); y = traj[i][i:Ng] / nrun; ax[1].loglog(tt, y, c + '-', lw=0.9, label='node born at $t_i=%d$' % i)
    ax[1].loglog(tt, m * np.sqrt(tt / i), c + ':', lw=1.4)
    print('node %d mean final degree %.1f, prediction %.1f' % (i, y[-1], m * np.sqrt((Ng - 1) / i)))
ax[1].set_xlabel('time $t$ (number of nodes)'); ax[1].set_ylabel('degree $k_i(t)$'); ax[1].legend(loc='upper left', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch36_ba_degree', params=dict(N=N, m=m))
# ---- 2. power-law fitting
def mle(x, xmin): x = x[x >= xmin]; return 1 + len(x) / np.sum(np.log(x / xmin))
al, n, nt = 2.5, 1000, 400
em, el = [], []
for _ in range(400):
    x = (1 - rng.random(n)) ** (-1 / (al - 1)); em.append(mle(x, 1))
    xs = np.sort(x)[::-1]; cc = np.arange(1, n + 1) / n
    s = np.polyfit(np.log(xs[:n // 2]), np.log(cc[:n // 2]), 1)[0]; el.append(1 - s)
em, el = np.array(em), np.array(el)
print('alpha=2.5 n=1000: MLE mean %.3f sd %.3f (theory sd %.3f);  log-log CCDF LS mean %.3f sd %.3f' % (em.mean(), em.std(), (al - 1) / np.sqrt(n), el.mean(), el.std()))
# lognormal masquerading as power law
xl = np.exp(rng.normal(0, 1.5, 4000)); xmin = np.quantile(xl, 0.9); tl = np.sort(xl[xl >= xmin]); nl = len(tl)
a_hat = mle(tl, xmin)
def nll(p):
    mu, sg = p[0], abs(p[1]); z = (np.log(tl) - mu) / sg
    return -np.sum(stats.norm.logpdf(z) - np.log(tl * sg)) + nl * stats.norm.logsf((np.log(xmin) - mu) / sg)
r = optimize.minimize(nll, [0.5, 1.5], method='Nelder-Mead'); mu_, sg_ = r.x[0], abs(r.x[1])
ll_pl = np.sum(np.log((a_hat - 1) / xmin) - a_hat * np.log(tl / xmin)); ll_ln = -r.fun
d = (np.log((a_hat - 1) / xmin) - a_hat * np.log(tl / xmin)) - (stats.norm.logpdf((np.log(tl) - mu_) / sg_) - np.log(tl * sg_) - stats.norm.logsf((np.log(xmin) - mu_) / sg_))
R = d.sum(); vz = R / (np.sqrt(nl) * d.std())
cdf_emp = np.arange(1, nl + 1) / nl
ccdf_emp = 1 - (cdf_emp - 1 / nl)
cpl = (tl / xmin) ** (1 - a_hat); cln = stats.norm.sf((np.log(tl) - mu_) / sg_) / stats.norm.sf((np.log(xmin) - mu_) / sg_)
print('lognormal tail n=%d: alpha_hat=%.2f, KS_PL=%.3f KS_LN=%.3f, loglik PL=%.1f LN=%.1f, R=%.1f normalized z=%.2f' % (nl, a_hat, np.max(np.abs(cpl - ccdf_emp)), np.max(np.abs(cln - ccdf_emp)), ll_pl, ll_ln, R, vz))
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.1))
ax[0].loglog(tl, ccdf_emp, 'k.', ms=3, label='lognormal tail')
ax[0].loglog(tl, cpl, 'r-', label='power-law MLE, $\\hat\\alpha=%.2f$' % a_hat)
ax[0].loglog(tl, cln, 'b--', label='truncated lognormal MLE')
ax[0].set_xlabel('$x$'); ax[0].set_ylabel('$P(X\\geq x)$'); ax[0].set_ylim(5e-4, 8); ax[0].legend(loc='upper right', fontsize=7.5)
bins = np.linspace(1.6, 3.4, 45)
ax[1].hist(em, bins, color='r', alpha=0.6, label='MLE'); ax[1].hist(el, bins, color='b', alpha=0.5, label='least squares on log CCDF')
ax[1].axvline(al, color='k', ls='--'); ax[1].set_xlabel('estimated exponent $\\hat\\alpha$ (true $2.5$)'); ax[1].set_ylabel('count in 400 samples'); ax[1].set_xlim(1.9, 3.1); ax[1].set_ylim(0, 150); ax[1].legend(loc='upper left', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch36_powerlaw_fit', params=dict(alpha=al, n=n))
# ---- 3. small world
Nw, kw = 1000, 10
ps = np.logspace(-3.5, 0, 14); Cs, Ls = [], []
for p in ps:
    c, l = [], []
    for sd in range(3):
        g = nx.connected_watts_strogatz_graph(Nw, kw, p, tries=100, seed=sd); c.append(nx.transitivity(g)); l.append(nx.average_shortest_path_length(g))
    Cs.append(np.mean(c)); Ls.append(np.mean(l))
g0 = nx.watts_strogatz_graph(Nw, kw, 0); C0 = nx.transitivity(g0); L0 = nx.average_shortest_path_length(g0)
print('WS ring: C0=%.4f (3(k-2)/(4(k-1))=%.4f) L0=%.2f (~N/2k=%.1f)' % (C0, 3 * (kw - 2) / (4 * (kw - 1)), L0, Nw / (2 * kw)))
for p, c, l in zip(ps, Cs, Ls): print('  p=%.4f C/C0=%.3f L/L0=%.3f' % (p, c / C0, l / L0))
fig, ax = plt.subplots(figsize=(5.2, 3.3))
ax.semilogx(ps, np.array(Cs) / C0, 'ko-', ms=4, label='$C(p)/C(0)$'); ax.semilogx(ps, np.array(Ls) / L0, 'rs--', ms=4, label='$L(p)/L(0)$')
ax.semilogx(ps, (1 - ps) ** 3, 'b:', label='$(1-p)^3$')
ax.set_xlabel('rewiring probability $p$'); ax.set_ylabel('normalised $C$ and $L$'); ax.set_ylim(0, 1.45); ax.legend(loc='upper center', ncol=3, fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch36_smallworld', params=dict(N=Nw, k=kw))
# ---- 4. assortativity via degree-preserving swaps
Ga = nx.barabasi_albert_graph(2000, 3, seed=5)
def swaps(G, sign, nit=60000):
    E = [tuple(e) for e in G.edges()]; Es = set(frozenset(e) for e in E); dg = dict(G.degree())
    for _ in range(nit):
        i, j = rng.integers(len(E), size=2)
        (a, b), (c, d) = E[i], E[j]
        if rng.random() < .5: c, d = d, c
        if len({a, b, c, d}) < 4 or frozenset((a, d)) in Es or frozenset((c, b)) in Es: continue
        delta = dg[a] * dg[d] + dg[c] * dg[b] - dg[a] * dg[b] - dg[c] * dg[d]
        if sign * delta > 0:
            Es -= {frozenset((a, b)), frozenset((c, d))}; Es |= {frozenset((a, d)), frozenset((c, b))}; E[i], E[j] = (a, d), (c, b)
    H = nx.Graph(); H.add_nodes_from(G); H.add_edges_from(E); return H
Gp, Gm = swaps(Ga, +1), swaps(Ga, -1)
def knn(G):
    d = dict(G.degree()); kn = nx.average_neighbor_degree(G); kk = np.array(sorted(set(d.values())))
    return kk, np.array([np.mean([kn[v] for v in G if d[v] == k]) for k in kk])
fig, ax = plt.subplots(figsize=(5.2, 3.3))
for Gx, st, lab in ((Ga, 'k.', 'BA original'), (Gp, 'r^', 'rewired assortative'), (Gm, 'bs', 'rewired disassortative')):
    r_ = nx.degree_assortativity_coefficient(Gx); kk, kn = knn(Gx); ax.loglog(kk, kn, st, ms=4, label='%s, $r=%.2f$' % (lab, r_)); print('assort', lab, 'r=%.3f' % r_, 'same degree sequence:', sorted(d for _, d in Gx.degree()) == sorted(d for _, d in Ga.degree()))
ax.set_xlabel('degree $k$'); ax.set_ylabel('$k_{nn}(k)$'); ax.set_ylim(3, 400); ax.legend(loc='upper left', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch36_assortativity')
# ---- 5. configuration model
Gc = nx.barabasi_albert_graph(120, 2, seed=3); kd = np.array([d for _, d in Gc.degree()]); stubs = np.repeat(np.arange(120), kd); M2 = len(stubs)
A = np.zeros((120, 120)); R = 20000
for _ in range(R):
    s = rng.permutation(stubs).reshape(-1, 2); np.add.at(A, (s[:, 0], s[:, 1]), 1); np.add.at(A, (s[:, 1], s[:, 0]), 1)
A /= R; iu = np.triu_indices(120, 1); pred = np.outer(kd, kd)[iu] / (M2 - 1)
print('config model: max |E[A_ij]-k_i k_j/(2m-1)| = %.4f; typical A_ij %.4f; hub pair (k=%d,%d): sim %.3f pred %.3f; k_i k_j/2m=%.3f' % (np.abs(A[iu] - pred).max(), pred.mean(), np.sort(kd)[-1], np.sort(kd)[-2], A[np.argsort(kd)[-1], np.argsort(kd)[-2]], kd.max() * np.sort(kd)[-2] / (M2 - 1), kd.max() * np.sort(kd)[-2] / M2))
fig, ax = plt.subplots(figsize=(5.2, 3.3)); ax.plot(pred, A[iu], 'k.', ms=2); ax.plot([0, pred.max()], [0, pred.max()], 'r--')
ax.set_xlabel('prediction $k_ik_j/(2m-1)$'); ax.set_ylabel('simulated mean $A_{ij}$'); fig.tight_layout(); fs.save(fig, 'ch36_config', params=dict(realisations=R))
# configuration model clustering vs real
Gs = nx.barabasi_albert_graph(5000, 3, seed=4); dd = np.array([d for _, d in Gs.degree()]); k1, k2 = dd.mean(), (dd ** 2).mean()
Cth = (k2 - k1) ** 2 / (5000 * k1 ** 3)
print('BA N=5000: <k>=%.2f <k2>=%.1f config-model C=%.4f measured transitivity=%.4f avg clustering=%.4f' % (k1, k2, Cth, nx.transitivity(Gs), nx.average_clustering(Gs)))
