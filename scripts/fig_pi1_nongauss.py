"""PI1#7: heavy-tailed regression residuals: histogram vs Gaussian, and exact / kNN mutual information vs the Gaussian formula."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
from scipy import stats
from sklearn.feature_selection import mutual_info_regression
rng = np.random.default_rng(3)
nu = 3; sc_t = 1 / np.sqrt(nu / (nu - 2))     # Student-t with 3 dof scaled to unit variance
dists = {'Laplace': stats.laplace(scale=1 / np.sqrt(2)), 't3': stats.t(nu, scale=sc_t), 'Gauss': stats.norm()}
from scipy.signal import fftconvolve
def mi_exact(a, d, dx=0.01):
    # Y = a X + eps, X~N(0,1), eps ~ d (unit variance). I = h(Y) - h(eps), by numerical convolution
    L = 14 * np.sqrt(1 + a**2) + 40; x = np.arange(-L, L + dx, dx); pe = d.pdf(x)
    kx = np.arange(-10 * a, 10 * a + dx, dx); py = fftconvolve(pe, stats.norm(scale=a).pdf(kx) * dx, mode='same')
    h = lambda p: -np.sum(p[p > 1e-300] * np.log2(p[p > 1e-300])) * dx
    return h(py) - h(pe)
dB = np.arange(-10, 31, 5.0); a = 10**(dB / 20)
I = {n: np.array([mi_exact(ai, d) for ai in a]) for n, d in dists.items()}
Ig = 0.5 * np.log2(1 + a**2)
print('gauss formula vs numeric gauss max err', np.max(np.abs(I['Gauss'] - Ig)))
dBf = np.linspace(-10, 30, 41); af = 10**(dBf / 20); If = 0.5 * np.log2(1 + af**2)
# kNN (KSG-type) check for t3
Nn = 20000; X = rng.standard_normal(Nn); ks = []
dks = [-5, 5, 15, 25]
for d in dks:
    ai = 10**(d / 20); Y = ai * X + dists['t3'].rvs(Nn, random_state=rng)
    ks.append(mutual_info_regression(X.reshape(-1, 1), Y, n_neighbors=5, random_state=0)[0] / np.log(2))
print('dB', dks, 'KSG t3', ks, 'exact t3', [mi_exact(10**(d / 20), dists['t3']) for d in dks], 'Gauss formula', [0.5 * np.log2(1 + 10**(d / 10)) for d in dks])
for d in (10, 20): i = list(dB).index(d) if d in dB else None
print('table dB:', dB, '\n Gauss', Ig, '\n Laplace', I['Laplace'], '\n t3', I['t3'])
print('kurtosis (flatness) Laplace', stats.laplace.stats(moments='k')[()] + 3, 't3 var-limited: infinite 4th moment')
# uncorrelated but dependent residual pair: common scale s^2 in {0.2,1.8}
s2 = np.array([0.2, 1.8]); w = np.array([0.5, 0.5])
g = np.linspace(-14, 14, 1401); dg = g[1] - g[0]; G1, G2 = np.meshgrid(g, g, indexing='ij')
pj = sum(wi * stats.norm(scale=np.sqrt(si)).pdf(G1) * stats.norm(scale=np.sqrt(si)).pdf(G2) for wi, si in zip(w, s2))
pm = sum(wi * stats.norm(scale=np.sqrt(si)).pdf(g) for wi, si in zip(w, s2))
mask = pj > 1e-300
MI = np.sum(pj[mask] * np.log2(pj[mask] / (pm[:, None] * pm[None, :])[mask])) * dg * dg
print('scale-mixture pair: MI bits', MI, 'flatness', 3 * np.sum(w * s2**2), 'mass', pj.sum() * dg * dg)
E = np.empty((200000, 2)); sm = rng.choice(np.sqrt(s2), 200000); E[:, 0] = sm * rng.standard_normal(200000); E[:, 1] = sm * rng.standard_normal(200000)
print('sample corr', np.corrcoef(E.T)[0, 1], 'corr of squares', np.corrcoef(E[:, 0]**2, E[:, 1]**2)[0, 1])
# figure
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
Nh = 2000000; bins = np.linspace(-8, 8, 65); bw = bins[1] - bins[0]; ce = 0.5 * (bins[1:] + bins[:-1])
ht = np.histogram(dists['t3'].rvs(Nh, random_state=rng), bins=bins)[0] / (Nh * bw)
hl = np.histogram(dists['Laplace'].rvs(Nh, random_state=rng), bins=bins)[0] / (Nh * bw)
xx = np.linspace(-8, 8, 500)
ax[0].semilogy(xx, stats.norm.pdf(xx), 'k-', label='Gaussian, same variance')
ax[0].semilogy(ce, hl, 'b-.', lw=1.4, label='Laplace residual')
ax[0].semilogy(ce, ht, 'r--', lw=1.4, label=r'Student-$t_3$ residual')
ax[0].set_ylim(1e-5, 2e3); ax[0].set_yticks([1e-5, 1e-3, 1e-1]); ax[0].set_xlabel(r'residual $\varepsilon/\sigma_\varepsilon$'); ax[0].set_ylabel('probability density'); ax[0].legend(loc='upper right', fontsize=8)
ax[1].axhline(0, color='k', lw=1.4, label='Gaussian formula (reference)')
ax[1].plot(dB, I['Laplace'] - Ig, 'bs-.', ms=4, mfc='none', label='exact, Laplace residual')
ax[1].plot(dB, I['t3'] - Ig, 'r^--', ms=4, mfc='none', label=r'exact, $t_3$ residual')
ax[1].plot(dks, np.array(ks) - 0.5 * np.log2(1 + 10**(np.array(dks) / 10)), 'gx', ms=6, label=r'kNN estimate, $t_3$, $N=2\times10^4$')
ax[1].set_xlabel(r'SNR $a^2\sigma_x^2/\sigma_\varepsilon^2$ (dB)'); ax[1].set_ylabel(r'$I(X;Y)-\frac{1}{2}\log_2(1+{\rm SNR})$ (bit)'); ax[1].set_ylim(-0.02, 0.45); ax[1].legend(loc='upper left', fontsize=7.5)
fig.tight_layout(); fs.save(fig, 'ch23_pi_nongauss', params=dict(nu=nu, N=Nn, seed=3))
