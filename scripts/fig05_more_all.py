import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt, LS
from scipy.stats import norm, binom
from scipy.optimize import brentq
lg = np.log2
def h2(p): return -p * lg(p) - (1 - p) * lg(1 - p)
Q = norm.sf
# ---- strong converse
d = .11; C = 1 - h2(d); V = d * (1 - d) * lg((1 - d) / d) ** 2; print('C,V', C, V)
R = np.linspace(.3, .7, 401); fig, ax = plt.subplots(figsize=(4.8, 3.2))
for i, n in enumerate([100, 1000, 10000]):
    ax.plot(R, Q(np.sqrt(n) * (C - R) / np.sqrt(V)), fs.C['krb'[i]], ls=LS[i], label='$n=%d$' % n)
ax.plot(R, np.clip(1 - C / R, 0, 1), 'g', ls=':', label=r'weak converse $1-C/R$')
ax.set_xlabel('rate $R$ (bit/use)'); ax.set_ylabel('error probability'); ax.axvline(C, color='0.6', lw=.6); ax.legend(loc='upper left'); ax.set_ylim(-.02, 1.02)
for n in [100, 1000, 10000]: print('n', n, 'R=0.55', Q(np.sqrt(n) * (C - .55) / np.sqrt(V)), 'R=.45', Q(np.sqrt(n) * (C - .45) / np.sqrt(V)))
fs.save(fig, 'ch05_more_strong', params=dict(delta=d, C=C, V=V, note='normal approximation Q(sqrt(n)(C-R)/sqrt(V))'))
# ---- Schalkwijk-Kailath
snr = 1.; Cg = .5 * lg(1 + snr); Vg = snr * (snr + 2) / (2 * (snr + 1) ** 2) * lg(np.e) ** 2; Rr = .8 * Cg; print('Cg,Vg', Cg, Vg)
n = np.arange(1, 61); fig, ax = plt.subplots(figsize=(4.8, 3.2))
Psk = 2 * Q(np.sqrt(3) * 2 ** (n * (Cg - Rr))); Pnf = Q(np.sqrt(n) * (Cg - Rr) / np.sqrt(Vg))
ax.semilogy(n, np.maximum(Psk, 1e-300), 'k', ls=LS[0], label='with feedback (Schalkwijk--Kailath)'); ax.semilogy(n, Pnf, 'r', ls=LS[1], label='no feedback (normal approx.)')
ax.set_xlabel('number of channel uses $n$'); ax.set_ylabel('error probability'); ax.set_ylim(1e-30, 1); ax.legend(loc='lower left', fontsize=8)
for nn in [5, 10, 20, 40]: print('n', nn, Psk[nn - 1], Pnf[nn - 1])
fs.save(fig, 'ch05_more_sk', params=dict(snr=snr, R=Rr, C=Cg, V=Vg))
# ---- fading with CSI
g = np.linspace(1e-6, 40, 400001); dg = g[1] - g[0]; pdf = np.exp(-g)
snrdB = np.arange(0, 31, 1.); res = []
for s_dB in snrdB:
    s = 10 ** (s_dB / 10); erg = np.sum(lg(1 + s * g) * pdf) * dg
    # water-filling over fade: P(g)=(1/lam - 1/g)+ ; E P = s
    def Ep(lam): return np.sum(np.maximum(1 / lam - 1 / g, 0) * pdf) * dg
    lam = brentq(lambda l: Ep(l) - s, 1e-6, 1e3, xtol=1e-12)
    Pg = np.maximum(1 / lam - 1 / g, 0); csit = np.sum(lg(1 + Pg * g) * pdf) * dg
    res.append((lg(1 + s), erg, csit, lg(1 + s * (-np.log(1 - .01))), lg(1 + s * (-np.log(1 - .1)))))
res = np.array(res); print('10dB', res[10]); print('0dB', res[0]); print('20dB', res[20]); print('30dB', res[30])
fig, ax = plt.subplots(figsize=(4.8, 3.3))
for i, (j, lab) in enumerate([(0, 'AWGN, no fading'), (2, 'Rayleigh, CSI at both ends'), (1, 'Rayleigh, CSI at receiver'), (4, '10 percent outage'), (3, '1 percent outage')]):
    ax.plot(snrdB, res[:, j], fs.C['krbcm'[i]], ls=LS[i], label=lab)
ax.set_xlabel('average SNR (dB)'); ax.set_ylabel('rate (bit per complex use)'); ax.legend(loc='upper left', fontsize=8)
fs.save(fig, 'ch05_more_fading', params=dict(model='h^2~Exp(1), Y=hX+Z, unit noise'))
# ---- source-channel cliff
s = np.linspace(-5, 25, 601); sl = 10 ** (s / 10); sdr = lambda D: -10 * np.log10(D)
a = sdr(1 / (1 + sl)); R0 = .5 * lg(1 + 10.); D0 = 2 ** (-2 * R0)
dig = np.where(sl >= 10, sdr(D0), 0.)
fig, ax = plt.subplots(figsize=(4.8, 3.2)); ax.plot(s, a, 'k', ls=LS[0], label='analog (uncoded) $=$ separation bound'); ax.plot(s, dig, 'r', ls=LS[1], label='digital, designed for 10 dB')
ax.set_xlabel('channel SNR (dB)'); ax.set_ylabel('reconstruction SDR (dB)'); ax.legend(loc='upper left', fontsize=8)
print('R0', R0, 'D0', D0, sdr(D0))
fs.save(fig, 'ch05_more_cliff', params=dict(design_snr_dB=10))
# ---- worst noise
x = np.linspace(-60, 60, 240001); dx = x[1] - x[0]
def hdiff(f): f = np.maximum(f, 1e-300); return -np.sum(f * lg(f)) * dx
def noise(kind):
    if kind == 'g': return norm.pdf(x)
    if kind == 'l': b = 1 / np.sqrt(2); return np.exp(-abs(x) / b) / (2 * b)
    if kind == 'u': a = np.sqrt(3); return np.where(abs(x) <= a, 1 / (2 * a), 0)
from scipy.signal import fftconvolve
sdb = np.arange(-5, 20.1, 2.5); out = {}
for k in 'glu':
    z = noise(k); hz = hdiff(z); print(k, 'var', np.sum(z * x ** 2) * dx, 'h', hz); v = []
    for s_dB in sdb:
        P = 10 ** (s_dB / 10); fy = fftconvolve(norm.pdf(x, scale=np.sqrt(P)), z, mode='same') * dx; v.append(hdiff(fy) - hz)
    out[k] = np.array(v)
cap = .5 * lg(1 + 10 ** (sdb / 10)); print('max dev gauss', abs(out['g'] - cap).max(), 'min lap-cap', (out['l'] - cap).min(), 'min uni-cap', (out['u'] - cap).min())
i10 = list(sdb).index(10.); print('10dB', cap[i10], out['l'][i10], out['u'][i10])
fig, ax = plt.subplots(figsize=(4.8, 3.2))
ax.plot(sdb, out['g'], 'k', ls=LS[0], label='Gaussian noise'); ax.plot(sdb, out['l'], 'r', ls=LS[1], marker='o', ms=3, label='Laplace noise'); ax.plot(sdb, out['u'], 'b', ls=LS[2], marker='s', ms=3, label='uniform noise')
ax.set_xlabel('SNR (dB)'); ax.set_ylabel('$I(X;X+Z)$ (bit)'); ax.legend(loc='upper left')
fs.save(fig, 'ch05_more_worstnoise', params=dict(note='numerical h(Y)-h(Z), Gaussian input, unit noise variance'))
# ---- BEC ARQ
rng = np.random.default_rng(3); eps = .2; k = 1000; N = 20000
T = k + rng.negative_binomial(k, 1 - eps, N); print('mean T', T.mean(), 'k/(1-eps)', k / (1 - eps), 'std', T.std(), np.sqrt(k * eps) / (1 - eps))
nn = np.arange(1150, 1400); pf = binom.cdf(k - 1, nn, 1 - eps)
fig, axs = plt.subplots(1, 2, figsize=(7.6, 3.1))
axs[0].hist(T, bins=60, density=True, color='0.8', edgecolor='k', lw=.4); axs[0].axvline(1250, color='r', ls='--'); axs[0].set_xlabel('uses $T$ for $k=1000$ bits'); axs[0].set_ylabel('probability density')
axs[1].semilogy(nn, pf, 'k'); axs[1].set_xlabel('fixed block length $n$'); axs[1].set_ylabel('failure probability'); axs[1].axvline(1250, color='r', ls='--')
for nq in [1250, 1300, 1350]: print('fail n', nq, binom.cdf(k - 1, nq, 1 - eps))
fs.save(fig, 'ch05_more_arq', params=dict(eps=eps, k=k, N=N))
