import numpy as np, figstyle as fs
from scipy.spatial import cKDTree
from scipy.special import digamma
from scipy.stats import norm
from scipy.integrate import trapezoid
plt = fs.plt
rng = np.random.default_rng(5); ln2 = np.log(2)
def hist_mi(x, y, B):
    ex = np.quantile(x, np.linspace(0, 1, B+1)[1:-1]); ey = np.quantile(y, np.linspace(0, 1, B+1)[1:-1])
    c = np.zeros((B, B)); np.add.at(c, (np.searchsorted(ex, x), np.searchsorted(ey, y)), 1)
    p = c/len(x); px = p.sum(1, keepdims=True); py = p.sum(0, keepdims=True); m = p > 0
    return (p[m]*np.log2(p[m]/(px@py)[m])).sum()
def ksg(x, y, k=4):
    z = np.c_[x, y]; n = len(x); d, _ = cKDTree(z).query(z, k=k+1, p=np.inf); e = d[:, -1]
    nx = cKDTree(x[:, None]).query_ball_point(x[:, None], e-1e-12, p=np.inf, return_length=True)-1
    ny = cKDTree(y[:, None]).query_ball_point(y[:, None], e-1e-12, p=np.inf, return_length=True)-1
    return (digamma(k)+digamma(n)-np.mean(digamma(nx+1)+digamma(ny+1)))/ln2
# bias of the histogram estimator, independent Gaussians
Ns = np.array([100, 300, 1000, 3000, 10000]); T = 200; Bs = [4, 8, 16]
fig, ax = plt.subplots(); sty = {4: ('ko', '-'), 8: ('rs', '--'), 16: ('b^', '-.')}
for B in Bs:
    m = []
    for N in Ns:
        m.append(np.mean([hist_mi(rng.standard_normal(N), rng.standard_normal(N), B) for _ in range(T)]))
    print('B', B, 'mean MI of independent', [f'{v:.5f}' for v in m], 'theory', [f'{(B-1)**2/(2*N*ln2):.5f}' for N in Ns])
    mk, ls = sty[B]; ax.loglog(Ns, m, mk, ls='none', label=f'simulation, $B={B}$'); ax.loglog(Ns, (B-1)**2/(2*Ns*ln2), color=mk[0], ls=ls, lw=1)
ax.set_xlabel('number of samples $N$'); ax.set_ylabel('mean MI estimate, independent data (bit)'); ax.legend(loc='lower left', fontsize=8)
fs.save(fig, 'ch06_more4_miest', params=dict(trials=T))
# estimator table
rho = 0.8; N = 2000; T2 = 60
def truth2():
    xs = np.linspace(-8, 8, 4001); ys = np.linspace(-6, 30, 7201); sig = 0.5
    phi = np.exp(-xs**2/2)/np.sqrt(2*np.pi); K = np.exp(-(ys[:, None]-xs[None, :]**2)**2/(2*sig**2))/np.sqrt(2*np.pi*sig**2)
    py = np.maximum(trapezoid(K*phi[None, :], xs, axis=1), 1e-300); return -trapezoid(py*np.log2(py), ys)-0.5*np.log2(2*np.pi*np.e*sig**2)
tr = [-0.5*np.log2(1-rho**2), truth2()]; print('truth', tr)
for case in (0, 1):
    r = {'gauss': [], 'hist8': [], 'hist16': [], 'ksg': []}
    for _ in range(T2):
        x = rng.standard_normal(N)
        y = rho*x+np.sqrt(1-rho**2)*rng.standard_normal(N) if case == 0 else x**2+0.5*rng.standard_normal(N)
        c = np.corrcoef(x, y)[0, 1]; r['gauss'].append(-0.5*np.log2(1-c*c)); r['hist8'].append(hist_mi(x, y, 8)); r['hist16'].append(hist_mi(x, y, 16)); r['ksg'].append(ksg(x, y))
    print('case', case, {k: (round(np.mean(v), 3), round(np.std(v), 3)) for k, v in r.items()})
