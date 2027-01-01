import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt, LS
from scipy.stats import norm
from scipy.optimize import brentq
lg = np.log2
def h2(p): p = np.clip(p, 1e-300, 1 - 1e-16); return -p * lg(p) - (1 - p) * lg(1 - p)
# A: BEC/BSC chain
print('A: C=%.4f, 1-h(.05)=%.4f, stage caps %.4f %.4f %.4f' % (0.72 * (1 - h2(.05)), 1 - h2(.05), .9, 1 - h2(.05), .8))
n = np.arange(1, 11); e, d = 0.1, 0.02
dn = (1 - (1 - 2 * d) ** n) / 2; raw = 0.9 ** n * (1 - h2(dn)); df = np.full(n.shape, 0.9 * (1 - h2(d)))
fig, ax = plt.subplots(); ax.plot(n, raw, 'ko-', label='plain cascade (no regeneration)'); ax.plot(n, df, 'r--s', label='decode-and-forward, $\\min_i C_i$')
ax.set_xlabel('number of hops $n$'); ax.set_ylabel('end-to-end capacity (bit per use)'); ax.legend(loc='upper right'); ax.set_ylim(0, 1.0)
fs.save(fig, 'ch04_more3_becchain', params=dict(eps=e, delta=d))
for k in (1, 2, 5, 10): print(' n=%d raw=%.4f df=%.4f' % (k, raw[k - 1], df[k - 1]))
# B: circulant sensor, M states on ring, correct 0.8, each neighbour 0.1
def ba(W, it=3000):
    p = np.ones(W.shape[0]) / W.shape[0]
    for _ in range(it):
        q = p @ W; c = np.exp(np.sum(W * np.log(W / q + 1e-300), 1)); p = p * c / np.sum(p * c)
    q = p @ W; return np.sum(p[:, None] * W * lg(W / q + 1e-300)), p
for M in (4, 8):
    W = np.zeros((M, M))
    for i in range(M): W[i, i] = .8; W[i, (i + 1) % M] = .1; W[i, (i - 1) % M] = .1
    H = -(.8 * lg(.8) + 2 * .1 * lg(.1)); print('B: M=%d formula %.4f BA %.4f H(row)=%.4f' % (M, lg(M) - H, ba(W)[0], H))
Ms = [2, 4, 8, 16]; fig, ax = plt.subplots(); x = np.linspace(0.0, 0.5, 201)
for i, M in enumerate(Ms):
    Hr = -(1 - x) * lg(np.maximum(1 - x, 1e-300)) - np.where(x > 0, x * lg(np.maximum(x / 2, 1e-300)), 0)  # neighbours: two outcomes x/2 each
    ax.plot(x, lg(M) - Hr if M > 2 else 1 - h2(x), color='krbc'[i], ls=LS[i], label='$M=%d$' % M)
ax.set_xlabel('total confusion probability $\\epsilon$'); ax.set_ylabel('capacity (bit per reading)'); ax.legend(loc='upper right')
fs.save(fig, 'ch04_more3_ring', params=dict(M=Ms))
# C: telemetry
Rs, Dm, k = 5e6, 0.02, 32 * 12 * 1e4; C = 1 - h2(Dm); print('C: C=%.4f rate=%.4f Mbit need=%.4f Mbit/s req rate %.4f' % (C, Rs * C / 1e6, k / 1e6, k / Rs))
dmax = brentq(lambda t: 1 - h2(t) - k / Rs, 1e-6, .3); print(' dmax=%.4f' % dmax)
def Rn(dl, n, eps):
    V = dl * (1 - dl) * lg((1 - dl) / dl) ** 2; return 1 - h2(dl) - np.sqrt(V / n) * norm.isf(eps) + lg(n) / (2 * n)
V = Dm * (1 - Dm) * lg((1 - Dm) / Dm) ** 2; print(' V=%.4f Rn(4000,1e-6)=%.4f -> %.4f Mbit/s; Qinv=%.3f' % (V, Rn(Dm, 4000, 1e-6), Rs * Rn(Dm, 4000, 1e-6) / 1e6, norm.isf(1e-6)))
for nn in (1000, 4000, 20000): print('  n=%d R=%.4f' % (nn, Rn(Dm, nn, 1e-6)))
dd = np.linspace(0.002, 0.06, 300); fig, ax = plt.subplots()
ax.plot(dd, Rs * (1 - h2(dd)) / 1e6, 'k-', label='capacity ($n\\to\\infty$)'); ax.plot(dd, Rs * Rn(dd, 4000, 1e-6) / 1e6, 'r--', label='$n=4000$, $P_e=10^{-6}$ (normal approx.)')
ax.plot(dd, Rs * Rn(dd, 1000, 1e-6) / 1e6, 'b-.', label='$n=1000$, $P_e=10^{-6}$'); ax.axhline(k / 1e6, color='g', ls=':', label='required $3.84$ Mbit/s')
ax.set_xlabel('raw bit-error probability $\\delta$'); ax.set_ylabel('data rate (Mbit/s)'); ax.legend(loc='upper right', fontsize=8)
fs.save(fig, 'ch04_more3_telemetry', params=dict(Rs=Rs))
# D: BER vs capacity
Cb = 1 - h2(.11); pb = np.linspace(0, 0.3, 301)
fig, ax = plt.subplots(); ax.plot(pb, Cb / (1 - h2(pb)), 'k-', label='$C/(1-h_b(P_b))$'); ax.axhline(Cb, color='r', ls='--', label='$C$ ($P_b\\to0$)'); ax.set_ylim(0, 1.6)
ax.set_xlabel('tolerated bit-error probability $P_b$'); ax.set_ylabel('information bits per channel use'); ax.legend(loc='upper left')
fs.save(fig, 'ch04_more3_ber', params=dict(C=Cb))
print('D: C=%.4f' % Cb)
for p in (.001, .01, .05, .11): print(' Pb=%.3f 1-h=%.4f R=%.4f' % (p, 1 - h2(p), Cb / (1 - h2(p))))
# E: three-level output, binary antipodal +-a, erasure zone |y|<t
a = 1.0
def cap3(a, t):
    pc = norm.sf(t - a); pe = norm.cdf(t - a) - norm.cdf(-t - a); pf = norm.cdf(-t - a)  # given x=+a: correct, erase, flipped
    return (pc + pf) * 0 + (1 - pe) * (1 - h2(pf / (1 - pe))), pc, pe, pf
ts = np.linspace(0, 2.5, 251); c3 = np.array([cap3(a, t)[0] for t in ts])
def soft(a):
    y = np.linspace(-a - 12, a + 12, 6001); dy = y[1] - y[0]; fm = .5 * (norm.pdf(y, a) + norm.pdf(y, -a)); return -np.sum(fm * lg(np.maximum(fm, 1e-300))) * dy - .5 * lg(2 * np.pi * np.e)
fig, ax = plt.subplots(); ax.plot(ts, c3, 'k-', label='three-level output'); ax.axhline(1 - h2(norm.sf(a)), color='r', ls='--', label='hard decision ($t=0$)'); ax.axhline(soft(a), color='g', ls=':', label='soft (analogue) output')
ax.set_xlabel('half-width $t/\\sigma$ of erasure zone'); ax.set_ylabel('bit per use'); ax.legend(loc='lower right'); ax.set_ylim(0.3, 0.52)
fs.save(fig, 'ch04_more3_erzone', params=dict(a=a))
j = np.argmax(c3); print('E: hard=%.4f soft=%.4f best t=%.2f C3=%.4f' % (1 - h2(norm.sf(a)), soft(a), ts[j], c3[j]))
for t in (0.5, ts[j]): print('  t=%.2f' % t, ['%.4f' % v for v in cap3(a, t)])
