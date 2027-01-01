import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt, LS
from scipy.stats import norm
from scipy.optimize import brentq
lg = np.log2
def h2(p): p = np.clip(p, 1e-300, 1 - 1e-16); return -p * lg(p) - (1 - p) * lg(1 - p)
def wf(s2, P):
    s2 = np.asarray(s2, float); nu = brentq(lambda v: np.sum(np.maximum(v - s2, 0)) - P, s2.min(), s2.max() + P + 1)
    return np.maximum(nu - s2, 0), nu
# ---- A water-filling regimes
s2 = np.array([.5, 1, 2, 4]); Ps = np.logspace(-2, 3, 200)
Cwf = [.5 * np.sum(lg(1 + wf(s2, P)[0] / s2)) for P in Ps]
fig, axs = plt.subplots(1, 2, figsize=(7.6, 3.2))
axs[0].loglog(Ps, Cwf, 'k', label='water-filling'); axs[0].loglog(Ps, .5 * np.log2(np.e) * Ps / s2.min(), 'r', ls='--', label='best channel only, low-$P$ line')
K = len(s2); axs[0].loglog(Ps, .5 * K * lg(Ps / K) - .5 * np.sum(lg(s2)) + 0 * Ps + .5 * K * 0, 'b', ls='-.', label='equal power, high-$P$ line'); axs[0].set_ylim(1e-2, 30)
axs[0].set_xlabel('total power $P$'); axs[0].set_ylabel('capacity (bit per use)'); axs[0].legend(fontsize=7, loc='lower right')
for i, P in enumerate([1, 5, 20]):
    p, nu = wf(s2, P); print('P', P, 'p', p, 'nu', nu, 'C', .5 * np.sum(lg(1 + p / s2)), 'flat', .5 * np.sum(lg(1 + P / K / s2)))
    axs[1].bar(np.arange(4) + (i - 1) * .27, p, width=.27, color='krb'[i], label='$P=%d$' % P)
axs[1].set_xticks(range(4)); axs[1].set_xticklabels(['%.1f' % v for v in s2]); axs[1].set_xlabel('noise variance $\\sigma_k^2$'); axs[1].set_ylabel('allocated power $P_k$'); axs[1].legend()
fs.save(fig, 'ch07_more_wf', params=dict(s2=s2.tolist()))
# ---- B OFDM
N = 64; h = np.array([1, .9]); hp = np.zeros(N); hp[:2] = h; Hk = np.fft.fft(hp)
Cm = np.array([[hp[(i - j) % N] for j in range(N)] for i in range(N)]); ev = np.linalg.eigvals(Cm); print('circulant eig check', np.abs(np.sort(np.abs(ev)) - np.sort(np.abs(Hk))).max())
g = np.abs(Hk) ** 2; print('gain range', g.min(), g.max(), 'mean', g.mean())
fig, axs = plt.subplots(1, 2, figsize=(7.6, 3.2)); k = np.arange(N // 2 + 1)
snrs = np.arange(-5, 26, 1.); Rwf = []; Rfl = []
for sd in snrs:
    P = N * 10 ** (sd / 10); inv = 1 / g; p, nu = wf(inv, P); Rwf.append(np.mean(lg(1 + p * g))); Rfl.append(np.mean(lg(1 + P / N * g)))
sd = 5.; P = N * 10 ** (sd / 10); p, nu = wf(1 / g, P); print('at 5dB', np.mean(lg(1 + p * g)), np.mean(lg(1 + P / N * g)), 'nu', nu, 'active', (p > 0).sum())
axs[0].semilogy(k, 1 / g[k], 'k', marker='.', ls='none', label='noise-to-gain $1/|H_k|^2$'); axs[0].axhline(nu, color='r', ls='--', label='water level $\\nu$ (5 dB)'); axs[0].set_ylim(.1, 30)
axs[0].set_xlabel('subcarrier index $k$ (of $N=64$)'); axs[0].set_ylabel('level'); axs[0].legend(fontsize=8, loc='upper center')
axs[1].plot(snrs, Rwf, 'k', label='water-filling'); axs[1].plot(snrs, Rfl, 'r', ls='--', label='equal power')
axs[1].set_xlabel('average SNR per subcarrier (dB)'); axs[1].set_ylabel('rate (bit per subcarrier)'); axs[1].legend(loc='upper left')
for a_, b_, c_ in list(zip(snrs, Rwf, Rfl))[::5]: print(a_, round(b_, 3), round(c_, 3))
fs.save(fig, 'ch07_more_ofdm', params=dict(h=h.tolist(), N=N))
# ---- C reverse water-filling for POD spectrum
Kn = 64; lam = np.arange(1, Kn + 1.) ** (-5 / 3)
def rwf(theta): Dk = np.minimum(theta, lam); return Dk.sum(), np.sum(.5 * lg(lam / Dk))
fig, axs = plt.subplots(1, 2, figsize=(7.6, 3.2)); theta = .01; Dt, Rt = rwf(theta); m = (lam > theta).sum(); print('theta', theta, 'modes', m, 'D', Dt, 'frac', Dt / lam.sum(), 'R', Rt, 'tot var', lam.sum())
axs[0].loglog(np.arange(1, Kn + 1), lam, 'k', marker='o', ms=3, ls='none', label='eigenvalues $\\lambda_k\\propto k^{-5/3}$'); axs[0].axhline(theta, color='r', ls='--', label='water level $\\theta=0.01$')
axs[0].set_xlabel('mode index $k$'); axs[0].set_ylabel('variance $\\lambda_k$'); axs[0].legend(fontsize=8, loc='lower left')
ths = np.logspace(-4.5, np.log10(lam[0]), 200); DR = np.array([rwf(t) for t in ths]); Dn = DR[:, 0] / lam.sum()
axs[1].semilogx(Dn, DR[:, 1], 'k', label='reverse water-filling'); 
axs[1].set_xlabel('normalised distortion $D/D_{\\max}$'); axs[1].set_ylabel('rate (bit per snapshot)'); axs[1].set_ylim(0, 150); axs[1].set_xlim(1e-4, 1)
for q in [.5, .1, .01]:
    i = np.argmin(abs(Dn - q)); print('D frac', q, 'R', DR[i, 1], 'modes', (lam > ths[i]).sum())
fs.save(fig, 'ch07_more_rwf', params=dict(K=Kn))
# ---- D ECSQ vs R(D)
xg = np.linspace(-9, 9, 360001); dxg = xg[1] - xg[0]; pg = norm.pdf(xg)
def ecsq(dl):
    idx = np.floor(xg / dl + .5).astype(int); u, inv = np.unique(idx, return_inverse=True)
    pm = np.bincount(inv, weights=pg) * dxg; cm = np.bincount(inv, weights=pg * xg) * dxg / pm
    Dd = np.sum(pg * (xg - cm[inv]) ** 2) * dxg; H = -np.sum(pm[pm > 0] * lg(pm[pm > 0])); return H, Dd
dls = np.logspace(-1.3, .5, 40); pts = np.array([ecsq(d) for d in dls]); 
def lloyd(L):
    c = np.linspace(-2, 2, L)
    for _ in range(300):
        t = (c[1:] + c[:-1]) / 2; idx = np.searchsorted(t, xg); cn = np.array([np.sum(pg[idx == j] * xg[idx == j]) / np.sum(pg[idx == j]) for j in range(L)]); c = cn
    t = (c[1:] + c[:-1]) / 2; idx = np.searchsorted(t, xg); return np.sum(pg * (xg - c[idx]) ** 2) * dxg
lm = [(b, lloyd(2 ** b)) for b in (1, 2, 3)]; print('Lloyd-Max', lm)
Rr = np.linspace(0, 5, 200); fig, ax = plt.subplots(figsize=(4.8, 3.2))
ax.plot(Rr, -10 * np.log10(2 ** (-2 * Rr)), 'k', label='$R(D)$ bound'); ax.plot(pts[:, 0], -10 * np.log10(pts[:, 1]), 'r', ls='--', label='uniform quantiser + entropy coding')
ax.plot([b for b, _ in lm], [-10 * np.log10(d) for _, d in lm], 'bo', label='Lloyd--Max, fixed length'); ax.set_xlabel('rate (bit per sample)'); ax.set_ylabel('SDR (dB)'); ax.set_xlim(0, 5); ax.set_ylim(0, 30); ax.legend(loc='upper left', fontsize=8)
for r_ in [1, 2, 3, 4]:
    i = np.argmin(abs(pts[:, 0] - r_)); print('R', pts[i, 0], 'D dB', -10 * np.log10(pts[i, 1]), 'bound dB', 6.0206 * pts[i, 0], 'rate gap', .5 * lg(1 / pts[i, 1]) * 0 + pts[i, 0] - .5 * lg(1 / pts[i, 1]))
fs.save(fig, 'ch07_more_ecsq', params=dict(source='N(0,1)'))
# ---- E test channel
rng = np.random.default_rng(7); n = 3000; D = .25; Xs = rng.standard_normal(n); a = 1 - D; Xh = a * Xs + np.sqrt(D * a) * rng.standard_normal(n)
print('var Xh', Xh.var(), 'mse', np.mean((Xs - Xh) ** 2), 'corr', np.corrcoef(Xs, Xh)[0, 1], 'orth', np.mean((Xs - Xh) * Xh))
fig, axs = plt.subplots(1, 2, figsize=(7.6, 3.2)); axs[0].plot(Xs, Xh, 'k.', ms=2); t = np.linspace(-3.5, 3.5, 3); axs[0].plot(t, t, 'r--', label='$\\hat X=X$'); axs[0].plot(t, a * t, 'b-', label='$\\hat X=0.75\\,X$')
axs[0].set_xlabel('source $X$'); axs[0].set_ylabel('reconstruction $\\hat X$'); axs[0].legend(loc='upper left', fontsize=8); axs[0].set_xlim(-3.5, 3.5); axs[0].set_ylim(-3.5, 3.5)
Dg = np.linspace(.01, 1, 200); axs[1].plot(Dg, .5 * lg(1 / Dg), 'k'); axs[1].plot([D], [1], 'ro'); axs[1].set_xlabel('distortion $D/\\sigma^2$'); axs[1].set_ylabel('$R(D)$ (bit per sample)')
fs.save(fig, 'ch07_more_testchannel', params=dict(D=D))
# ---- F BPSK soft/hard
def Csoft(sig):
    y = np.linspace(-1 - 10 * sig - 4, 1 + 10 * sig + 4, 200001); dy = y[1] - y[0]
    py = .5 * (norm.pdf(y, 1, sig) + norm.pdf(y, -1, sig)); hy = -np.sum(py[py > 1e-300] * lg(py[py > 1e-300])) * dy; return hy - .5 * lg(2 * np.pi * np.e * sig ** 2)
sg = np.logspace(-1.3, 1.0, 160); Cs = np.array([Csoft(s) for s in sg]); Chd = 1 - h2(norm.sf(1 / sg)); Cg = .5 * lg(1 + 1 / sg ** 2)
def ebn0(C, s): return 10 * np.log10(1 / (2 * C * s ** 2))
fig, ax = plt.subplots(figsize=(4.8, 3.3))
for i, (C_, lab) in enumerate([(Cg, 'Gaussian input'), (Cs, 'BPSK, soft decision'), (Chd, 'BPSK, hard decision')]):
    ok = C_ > 1e-3; ax.plot(ebn0(C_[ok], sg[ok]), C_[ok], fs.C['krb'[i]], ls=LS[i], label=lab)
ax.set_xlabel('$E_b/N_0$ (dB)'); ax.set_ylabel('code rate $R$ (bit per channel use)'); ax.set_xlim(-2, 10); ax.set_ylim(0, 1.05); ax.legend(loc='lower right', fontsize=8)
for R_ in [.5, .25, .1]:
    for nm, C_ in [('gauss', Cg), ('soft', Cs), ('hard', Chd)]:
        f = lambda ls_: np.interp(ls_, np.log(sg), C_) - R_; s_ = np.exp(brentq(f, np.log(sg[0]), np.log(sg[-1]))); print(R_, nm, 'sigma', s_, 'EbN0 dB', ebn0(R_, s_))
for nm, C_ in [('soft', Cs), ('hard', Chd), ('gauss', Cg)]:
    j = np.where(C_ > 1e-3)[0][-1]; print('low-rate limit', nm, ebn0(C_[j], sg[j]), 'at R', C_[j])
fs.save(fig, 'ch07_more_bpsk', params=dict(note='Es=1, N0=2 sigma^2, Eb/N0=1/(2 R sigma^2)'))
