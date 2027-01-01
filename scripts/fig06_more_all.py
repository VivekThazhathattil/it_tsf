import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt, LS
from scipy.special import digamma
from scipy.signal import fftconvolve
lg = np.log2
# ---- EPI / CLT : sums of uniforms
dx = 2e-4; x = np.arange(0, 12, dx); u = np.where((x >= 0) & (x < 1), 1., 0.)
def hnum(f): f = f[f > 1e-300]; return -np.sum(f * lg(f)) * dx
f = u.copy(); ks = range(1, 11); gap = []; rat = []
for k in ks:
    if k > 1: f = fftconvolve(f, u)[:len(x)] * dx
    m = np.sum(x * f) * dx; v = np.sum((x - m) ** 2 * f) * dx; h = hnum(f); hg = .5 * lg(2 * np.pi * np.e * v)
    gap.append(hg - h); rat.append(2 ** (2 * h) / (2 * np.pi * np.e) / v); print(k, 'var', v, 'h', h, 'gap', hg - h, 'N/var', rat[-1])
fig, axs = plt.subplots(1, 2, figsize=(7.6, 3.1))
axs[0].semilogy(list(ks), gap, 'k', marker='o', ms=4); axs[0].set_xlabel('number of terms $k$'); axs[0].set_ylabel('$h_{\\rm Gauss}-h$ (bit)')
axs[1].plot(list(ks), rat, 'r', marker='s', ms=4, ls='--'); axs[1].set_xlabel('number of terms $k$'); axs[1].set_ylabel('$N(S_k)/\\mathrm{Var}\\,S_k$'); axs[1].set_ylim(.9, 1.0)
fs.save(fig, 'ch06_more_epi', params=dict(dx=dx))
# ---- estimating h
from scipy.spatial import cKDTree
rng = np.random.default_rng(5); htrue = .5 * lg(2 * np.pi * np.e); Ns = np.unique(np.round(np.logspace(1, 4.7, 14)).astype(int)); reps = 40
res = {k: [] for k in ['hist10', 'hist_scott', 'kl']}
for N in Ns:
    e = {k: [] for k in res}
    for r in range(reps if N < 20000 else 10):
        s = rng.standard_normal(N)
        c, ed = np.histogram(s, bins=10); p = c / N; w = ed[1] - ed[0]; e['hist10'].append(-np.sum(p[p > 0] * lg(p[p > 0] / w)))
        w = 3.49 * s.std() * N ** (-1 / 3); nb = max(int(np.ceil(np.ptp(s) / w)), 2); c, ed = np.histogram(s, bins=nb); p = c / N; w = ed[1] - ed[0]; e['hist_scott'].append(-np.sum(p[p > 0] * lg(p[p > 0] / w)))
        ss = np.sort(s); d1 = np.diff(ss); rho = np.minimum(np.r_[np.inf, d1], np.r_[d1, np.inf]); rho = np.maximum(rho, 1e-300)
        e['kl'].append((digamma(N) - digamma(1) + np.log(2) + np.mean(np.log(rho))) / np.log(2))
    for k in res: res[k].append((np.mean(e[k]) - htrue, np.std(e[k])))
res = {k: np.array(v) for k, v in res.items()}
fig, ax = plt.subplots(figsize=(4.8, 3.2))
for i, (k, lab) in enumerate([('hist10', 'histogram, 10 bins'), ('hist_scott', 'histogram, Scott width'), ('kl', 'nearest neighbour (KL)')]):
    ax.errorbar(Ns, res[k][:, 0], yerr=res[k][:, 1], color=fs.C['krb'[i]], ls=LS[i], capsize=2, lw=1.1, label=lab)
ax.set_xscale('log'); ax.axhline(0, color='0.6', lw=.6); ax.set_xlabel('sample size $N$'); ax.set_ylabel('error of $\\hat h$ (bit)'); ax.legend(loc='lower right', fontsize=8); ax.set_ylim(-.8, .4)
for N, a, b, c in zip(Ns, res['hist10'], res['hist_scott'], res['kl']): print(N, np.round(a, 3), np.round(b, 3), np.round(c, 3))
fs.save(fig, 'ch06_more_estimate', params=dict(true_h=htrue, reps=reps))
# ---- max entropy densities, variance 1
t = np.linspace(-4, 4, 2001); fig, ax = plt.subplots(figsize=(4.8, 3.2))
b = 1 / np.sqrt(2); a = np.sqrt(3)
ax.plot(t, np.exp(-t ** 2 / 2) / np.sqrt(2 * np.pi), 'k', ls=LS[0], label='Gaussian, $h=2.05$')
ax.plot(t, np.exp(-abs(t) / b) / (2 * b), 'r', ls=LS[1], label='Laplace, $h=1.94$')
ax.plot(t, np.where(abs(t) <= a, 1 / (2 * a), np.nan), 'b', ls=LS[2], label='uniform, $h=1.79$')
te = t + 1; ax.plot(te, np.where(te >= 0, np.exp(-te), np.nan), 'c', ls=LS[3], label='exponential, $h=1.44$')
ax.set_xlabel('$x$'); ax.set_ylabel('density $f(x)$'); ax.legend(fontsize=8)
fs.save(fig, 'ch06_more_maxent', params=dict(note='unit variance; shifted exponential has mean 0'))
# ---- correlation vs MI
rho = np.linspace(0, .999, 400); fig, axs = plt.subplots(1, 2, figsize=(7.6, 3.2))
rng = np.random.default_rng(2); X = rng.uniform(-1, 1, 1500); s = .1; Y = X ** 2 + s * rng.standard_normal(1500)
print('corr', np.corrcoef(X, Y)[0, 1])
axs[0].plot(X, Y, 'k.', ms=2); axs[0].set_xlabel('$X$'); axs[0].set_ylabel('$Y=X^2+0.1\\,Z$')
# I = h(Y)-h(Z)
yy = np.arange(-1, 2, 1e-4); fx = lambda y: 0 
# density of X^2 on [0,1]: 1/(2 sqrt(w)); convolve with gaussian numerically
w = np.arange(1e-6, 1, 1e-5); fw = 1 / (2 * np.sqrt(w)); yv = np.arange(-.6, 1.6, 1e-3); 
fy = np.array([np.sum(fw * np.exp(-(y - w) ** 2 / (2 * s * s)) / (s * np.sqrt(2 * np.pi))) * 1e-5 for y in yv]); fy /= np.sum(fy) * 1e-3
hy = -np.sum(fy[fy > 0] * lg(fy[fy > 0])) * 1e-3; hz = .5 * lg(2 * np.pi * np.e * s * s); Imi = hy - hz; print('I(X;Y)', Imi, 'hy', hy, 'hz', hz)
axs[1].plot(rho, -.5 * lg(1 - rho ** 2), 'k', ls=LS[0], label='bivariate Gaussian'); axs[1].plot([0], [Imi], 'ro', label='$Y=X^2+0.1Z$: $\\rho=0$, $I=%.2f$' % Imi)
axs[1].plot([-.45 * -1], [-.5 * lg(1 - .45 ** 2)], 'bs', label='$\\rho_{uv}=0.45$: $I=0.16$')
axs[1].set_xlabel('correlation coefficient $|\\rho|$'); axs[1].set_ylabel('$I(X;Y)$ (bit)'); axs[1].set_ylim(0, 3.5); axs[1].legend(loc='upper left', fontsize=8)
fs.save(fig, 'ch06_more_corr', params=dict(noise=s, I=float(Imi)))
# ---- PAM shaping gap
def I_pam(M, snr_db):
    snr = 10 ** (snr_db / 10); pts = (2 * np.arange(M) - (M - 1)); pts = pts / np.sqrt(np.mean(pts ** 2)) * np.sqrt(snr)
    y = np.linspace(-pts.max() - 8, pts.max() + 8, 40001); dy = y[1] - y[0]
    pyx = np.exp(-(y[None, :] - pts[:, None]) ** 2 / 2) / np.sqrt(2 * np.pi); py = pyx.mean(0)
    return -np.sum(py[py > 0] * lg(py[py > 0])) * dy - .5 * lg(2 * np.pi * np.e)
sd = np.arange(-5, 31, 1.); fig, ax = plt.subplots(figsize=(4.8, 3.3))
ax.plot(sd, .5 * lg(1 + 10 ** (sd / 10)), 'k', ls=LS[0], label='Gaussian input'); 
for i, M in enumerate([2, 4, 8, 16]): ax.plot(sd, [I_pam(M, v) for v in sd], fs.C['rbcm'[i]], ls=LS[i + 1], label='%d-PAM' % M)
ax.set_xlabel('SNR (dB)'); ax.set_ylabel('$I(X;Y)$ (bit per real use)'); ax.legend(fontsize=8)
fs.save(fig, 'ch06_more_pam', params=dict(note='uniform M-PAM inputs, numerical h(Y)-h(Z)'))
for v in [10, 20, 30]: print(v, .5 * lg(1 + 10 ** (v / 10)), [round(I_pam(M, v), 3) for M in (2, 4, 8, 16)])
print('shaping gap', .5 * lg(np.pi * np.e / 6), 10 * np.log10(np.pi * np.e / 6))
# ---- capacity vs SNR, 6 dB per bit
sd = np.linspace(-10, 60, 300); fig, ax = plt.subplots(figsize=(4.8, 3.2)); ax.plot(sd, .5 * lg(1 + 10 ** (sd / 10)), 'k', label='$C=\\frac{1}{2}\\log_2(1+\\mathrm{SNR})$')
ax.plot(sd, sd / (20 * np.log10(2)), 'r', ls='--', label='$\\mathrm{SNR}_{\\rm dB}/6.02$ (high-SNR line)'); ax.plot([40], [.5 * lg(1 + 1e4)], 'bo')
ax.set_ylim(0, 10); ax.set_xlabel('SNR (dB)'); ax.set_ylabel('capacity (bit per real sample)'); ax.legend(loc='upper left', fontsize=8)
print('C 40dB', .5 * lg(1 + 1e4), 'C 0dB', .5, 'C 20dB', .5 * lg(101))
fs.save(fig, 'ch06_more_snr', params={})
