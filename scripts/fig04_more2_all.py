import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt, LS
from scipy.stats import norm
from scipy.optimize import minimize_scalar, brentq
lg = np.log2
def h2(p): p = np.clip(p, 1e-300, 1 - 1e-16); return -p * lg(p) - (1 - p) * lg(1 - p)
# ---- A random-coding exponent, BSC(0.11)
d = 0.11
E0 = lambda r: r - (1 + r) * lg(d ** (1 / (1 + r)) + (1 - d) ** (1 / (1 + r)))
C = 1 - h2(d); R0 = E0(1.0)
eps = 1e-6; Rcrit = (E0(1 + eps) - E0(1 - eps)) / (2 * eps)
def Er(R, rmax): return max(E0(r) - r * R for r in np.linspace(0, rmax, 4001))
Rs = np.linspace(0.0, C - 1e-3, 300)
fig, ax = plt.subplots()
Esp = [Er(R, 60) for R in Rs]; Erc = [Er(R, 1) for R in Rs]
ax.plot(Rs, Esp, 'r--', label=r'sphere packing $E_{\rm sp}(R)$ (upper bound)'); ax.plot(Rs, Erc, 'k-', label=r'random coding $E_r(R)$')
ax.axvline(C, color='g', ls=':'); ax.axvline(Rcrit, color='b', ls='-.', lw=1)
ax.set_xlabel('rate $R$ (bit per use)'); ax.set_ylabel('exponent $E(R)$ (bit per use)'); ax.legend(loc='upper right'); ax.set_ylim(0, 0.7)
fs.save(fig, 'ch04_more2_rcexp', params=dict(delta=d, C=C, R0=R0, Rcrit=Rcrit))
print('A: C=%.4f R0=%.4f Rcrit=%.4f' % (C, R0, Rcrit))
for R in (0.3, 0.4, 0.45): e = Er(R, 1); print(' R=%.2f Er=%.4f n(1e-6)=%.0f' % (R, e, lg(1e6) / e))
# ---- B sphere packing geometry
fig, (a1, a2) = plt.subplots(1, 2, figsize=(8.6, 3.3))
n = np.array([20, 100, 1000]); rr = np.linspace(0.0, 0.5, 400)
from scipy.special import gammaln
def logvol(n, r):  # log2 of Hamming ball volume radius r*n
    k = np.floor(r * n); return (gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1)) / np.log(2)
for i, nn in enumerate(n): a1.plot(rr, logvol(nn, rr) / nn, color='krb'[i], ls=LS[i], label='$n=%d$' % nn)
a1.plot(rr, h2(rr), 'g:', label=r'$h_b(r)$, $n\to\infty$'); a1.set_xlabel('relative radius $r=\\rho/n$'); a1.set_ylabel(r'$\frac{1}{n}\log_2 V(n,\rho)$ (bit)'); a1.legend(loc='lower right')
x = np.linspace(1e-3, 0.5, 400); gv = 1 - h2(x); ham = np.where(x / 2 < 0.5, 1 - h2(x / 2), 0)
a2.plot(x, gv, 'k-', label='Gilbert--Varshamov (achievable)'); a2.plot(x, ham, 'r--', label='Hamming (sphere packing) bound')
a2.axvline(2 * d, color='g', ls=':'); a2.set_xlabel('relative minimum distance $d_{\\min}/n$'); a2.set_ylabel('rate $R$ (bit per use)'); a2.legend(loc='upper right')
fs.save(fig, 'ch04_more2_sphere', params=dict(n=list(n), delta=d))
print('B: Hb(0.11)=%.4f 1-Hb(.22)=%.4f 1-Hb(.11)=%.4f' % (h2(.11), 1 - h2(.22), 1 - h2(.11)))
# volume near surface: fraction of ball radius 0.11n within 0.9 of radius
for nn in (100, 1000):
    k = int(0.11 * nn); k2 = int(0.9 * k); print(' n=%d frac inside 0.9r: %.3g' % (nn, 2.0 ** (logvol(nn, k2 / nn) - logvol(nn, k / nn))))
# ---- C capacity, rate, bits vs nats
p = np.linspace(0, 1, 401); q = p * (1 - d) + (1 - p) * d; I = h2(q) - h2(d)
fig, ax = plt.subplots(); ax.plot(p, I, 'k-', label=r'$\mathrm{I}(X;Y)$ for $P(X{=}1)=p$')
ax.axhline(C, color='g', ls=':', label='capacity $C$'); ax.axhline(0.4, color='r', ls='--', label='rate $R=0.4$ of a code')
ax.fill_between(p, 0, I, where=I >= 0.4, color='0.85'); ax.set_xlabel('input law $p=\\Pr(X=1)$'); ax.set_ylabel('bit per channel use')
sec = ax.secondary_yaxis('right', functions=(lambda v: v * np.log(2), lambda v: v / np.log(2))); sec.set_ylabel('nat per channel use'); ax.legend(loc='lower center')
fs.save(fig, 'ch04_more2_capdiff', params=dict(delta=d))
print('C: C nat=%.4f' % (C * np.log(2)))
# ---- D intermittency detection: hard vs soft
snr_db = np.linspace(-10, 14, 121); a = 10 ** (snr_db / 20)  # a/sigma, SNR=a^2/sigma^2
def soft(a):
    y = np.linspace(-a - 12, a + 12, 6001); dy = y[1] - y[0]; f1 = norm.pdf(y, a); f0 = norm.pdf(y, -a); fm = .5 * (f1 + f0)
    hy = -np.sum(fm * lg(np.maximum(fm, 1e-300))) * dy; hz = .5 * lg(2 * np.pi * np.e); return hy - hz
Ch = 1 - h2(norm.sf(a)); Cs = np.array([soft(x) for x in a]); Cg = .5 * lg(1 + a ** 2)
fig, ax = plt.subplots(); ax.plot(snr_db, Cg, 'g:', label=r'Gaussian input $\frac{1}{2}\log_2(1+\mathrm{SNR})$'); ax.plot(snr_db, Cs, 'k-', label='binary input, soft (analogue) output')
ax.plot(snr_db, Ch, 'r--', label='binary input, thresholded output (BSC)'); ax.plot(snr_db, np.ones_like(snr_db), color='0.6', lw=0.8)
ax.set_xlabel(r'$\mathrm{SNR}=a^2/\sigma^2$ (dB)'); ax.set_ylabel('bit per use'); ax.set_ylim(0, 1.6); ax.legend(loc='upper left')
fs.save(fig, 'ch04_more2_hardsoft')
for s in (-5, 0, 5, 9): j = np.argmin(abs(snr_db - s)); print('D: SNR %d dB: delta=%.4f hard=%.4f soft=%.4f gauss=%.4f' % (s, norm.sf(a[j]), Ch[j], Cs[j], Cg[j]))
j = np.argmin(abs(a - 1)); print(' a/sigma=1 -> SNR dB %.2f' % snr_db[j])
print(' a=1: delta=%.4f hard=%.4f soft=%.4f gauss=%.4f' % (norm.sf(1), 1 - h2(norm.sf(1)), soft(1.0), .5))
# ---- E union of two channels
C1, C2 = 1.0, C; pp = np.linspace(0, 1, 401); f = h2(pp) + pp * C1 + (1 - pp) * C2
Cu = lg(2 ** C1 + 2 ** C2); ps = 2 ** C1 / (2 ** C1 + 2 ** C2)
fig, ax = plt.subplots(); ax.plot(pp, f, 'k-', label=r'$h_b(p)+pC_1+(1-p)C_2$'); ax.plot(pp, pp * C1 + (1 - pp) * C2, 'r--', label='time-sharing average $pC_1+(1-p)C_2$')
ax.plot(pp, h2(pp), 'b-.', label='information in the choice, $h_b(p)$'); ax.plot([ps], [Cu], 'go'); ax.axhline(Cu, color='g', ls=':')
ax.set_xlabel('probability $p$ of using channel 1'); ax.set_ylabel('bit per use'); ax.legend(loc='lower center')
fs.save(fig, 'ch04_more2_union', params=dict(C1=C1, C2=C2))
print('E: C=%.4f p*=%.4f  C1+... noiseless+BSC; avg at p*=%.4f' % (Cu, ps, ps * C1 + (1 - ps) * C2))
