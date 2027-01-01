"""S13 figures: (a) degree CCDF of PA with additive attractiveness vs exact solution, (b) growth exponent of nodes in the fitness model."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
from scipy.optimize import brentq
rng = np.random.default_rng(1)
N, m = 20000, 3
def attract(A):
    k = np.zeros(N); k[:m+1] = m
    for t in range(m+1, N):
        p = k[:t]+A; p = p/p.sum(); tg = rng.choice(t, size=m, replace=False, p=p); k[tg] += 1; k[t] = m
    return k
def exact(A, K=3000):
    r = m/(2*m+A); p = np.zeros(K); p[m] = 1/(1+r*(m+A))
    for k in range(m+1, K): p[k] = r*(k-1+A)*p[k-1]/(1+r*(k+A))
    return p
def bb(Nn, mm, eta):
    k = np.zeros(Nn); k[:mm+1] = mm; hist = {}
    for t in range(mm+1, Nn):
        c = np.cumsum(eta[:t]*k[:t]); tg = set()
        while len(tg) < mm: tg.add(int(np.searchsorted(c, rng.random()*c[-1])))
        for j in tg: k[j] += 1
        k[t] = mm
        if t in (2000, 19999): hist[t] = k[:400].copy()
    return k, hist
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
for A, col, ls in [(-1.5, 'r', '-'), (0, 'k', '-'), (3, 'b', '-')]:
    k = attract(A); ks = np.arange(m, 400); ccdf = np.array([(k >= x).mean() for x in ks])
    ax[0].loglog(ks, ccdf, 'o', color=col, ms=3, mfc='none', label=r'$A=%g$, $\gamma=%g$' % (A, 3+A/m))
    p = exact(A); ax[0].loglog(ks, [p[x:].sum() for x in ks], '--', color=col, lw=1)
ax[0].set_xlabel(r'degree $k$'); ax[0].set_ylabel(r'$P(\mathrm{degree}\geq k)$'); ax[0].legend(loc='lower left'); ax[0].text(0.97, 0.97, '(a)', transform=ax[0].transAxes, va='top', ha='right')
Nn = 20000; eta = rng.random(Nn); k, h = bb(Nn, 2, eta)
C = brentq(lambda C: C*np.log(C/(C-1))-2, 1.0001, 3)
t = np.arange(400); sel = np.arange(20, 400)
b = np.log(h[19999][sel]/h[2000][sel])/np.log(19999/2000)
ax[1].plot(eta[sel], b, '.', color='c', ms=3, alpha=0.5)
ed = np.linspace(0, 1, 11); ec = 0.5*(ed[1:]+ed[:-1]); bm = [b[(eta[sel] >= lo) & (eta[sel] < hi)].mean() for lo, hi in zip(ed[:-1], ed[1:])]
ax[1].plot(ec, bm, 'bs', ms=5, label='simulation (bin means), $N=2\\times10^4$')
e = np.linspace(0, 1, 50); ax[1].plot(e, e/C, 'r-', label=r'$\eta/C^{*}$, $C^{*}=%.3f$' % C); ax[1].plot(e, 0.5+0*e, 'k--', label='BA: $1/2$')
ax[1].set_xlabel(r'fitness $\eta$'); ax[1].set_ylabel(r'growth exponent $\beta$ of $k_i\propto t^{\beta}$'); ax[1].legend(loc='upper left'); ax[1].text(0.97, 0.05, '(b)', transform=ax[1].transAxes, ha='right')
ax[1].set_ylim(-0.1, 1.05)
fs.save(fig, 'ch36_gt_pa', source_data=['simulation (this script)'], params=dict(N=N, m=m, A=[-1.5, 0, 3], fitness='uniform(0,1)', Nfit=Nn))
