import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt, LS
from scipy.stats import norm
from scipy.optimize import brentq
from scipy.integrate import quad
lg = np.log2
def h2(p): p = np.clip(p, 1e-300, 1 - 1e-16); return -p * lg(p) - (1 - p) * lg(1 - p)
rng = np.random.default_rng(1)
# ---- A Fano
fig, ax = plt.subplots()
for i, M in enumerate((4, 16)):
    pe = np.linspace(0, 1 - 1 / M, 400); g = h2(pe) + pe * lg(M - 1); ax.plot(g, pe, color='kr'[i], ls=LS[i], label='Fano bound, $M=%d$' % M)
    H = []; P = []
    for _ in range(1500):
        al = 10 ** rng.uniform(-1.5, 0.5); J = rng.dirichlet(np.full(M, al), size=M).reshape(M, M) * 0 + rng.dirichlet(np.full(M * M, al)).reshape(M, M)  # joint P(x,y)
        py = J.sum(0); post = J / np.maximum(py, 1e-300); Hc = -np.sum(J * lg(np.maximum(post, 1e-300)))
        Pe = 1 - J.max(0).sum(); H.append(Hc); P.append(Pe)
        assert Hc <= h2(Pe) + Pe * lg(M - 1) + 1e-9
    ax.plot(H, P, '.', color='bg'[i], ms=2.5, label='random joint laws, $M=%d$' % M)
ax.set_xlabel(r'$H(X|Y)$ (bit)'); ax.set_ylabel(r'MAP error probability $P_e$'); ax.legend(loc='upper left', fontsize=8)
fs.save(fig, 'ch05_more2_fano', params=dict(M=[4, 16], n_random=1500))
g4 = lambda pe: h2(pe) + pe * 2 * 0 + pe * lg(3)
print('A: M=4 H=1 bit -> Pe >=', brentq(lambda p: h2(p) + p * lg(3) - 1, 0, .75))
print(' M=16 H=1: ', brentq(lambda p: h2(p) + p * lg(15) - 1, 0, 15 / 16), ' M=4, Pe=0.1:', h2(.1) + .1 * lg(3))
# ---- B orthogonal signalling
def pe_orth(k, ebn0_db):
    M = 2.0 ** k; mu = np.sqrt(2 * k * 10 ** (ebn0_db / 10))
    f = lambda x: norm.pdf(x - mu) * np.exp((M - 1) * norm.logcdf(x))
    v = quad(f, mu - 12, mu + 12 + 3 * np.sqrt(2 * np.log(M)) + 8, limit=400, points=[np.sqrt(2 * np.log(M))])[0]
    return (1 - v) * M / 2 / (M - 1)  # bit error prob
EbN = np.linspace(-2, 10, 80); fig, ax = plt.subplots()
for i, k in enumerate((1, 2, 4, 8, 12, 16)):
    ax.semilogy(EbN, [max(pe_orth(k, e), 1e-12) for e in EbN], color='krbcmg'[i], ls=LS[i], label='$k=%d$' % k)
ax.axvline(10 * np.log10(np.log(2)), color='0.5', ls=':', lw=1.2)
ax.set_xlabel(r'$E_b/N_0$ (dB)'); ax.set_ylabel('bit error probability'); ax.set_ylim(1e-9, 1); ax.set_xlim(-2, 10); ax.legend(loc='lower left', ncol=2, fontsize=8)
fs.save(fig, 'ch05_more2_orth', params=dict(k=[1, 2, 4, 8, 12, 16]))
print('B: limit dB', 10 * np.log10(np.log(2)))
for k in (1, 4, 16): print(' k=%d: Pb at 0 dB %.3g, 3 dB %.3g, 6dB %.3g' % (k, pe_orth(k, 0), pe_orth(k, 3), pe_orth(k, 6)))
# threshold Eb/N0 for Pb=1e-3 per k
for k in (1, 4, 8, 16): 
    try: print(' k=%d Eb/N0 for Pb=1e-3: %.2f dB' % (k, brentq(lambda e: pe_orth(k, e) - 1e-3, -1.5, 12)))
    except Exception as ex: print(k, ex)
# ---- C Gaussian random-coding exponent
def E0_num(rho, snr):
    s = 1 / (1 + rho); P = snr
    def inner(y): return quad(lambda x: norm.pdf(x, 0, np.sqrt(P)) * norm.pdf(y - x) ** s, -12 * np.sqrt(P), 12 * np.sqrt(P), limit=200)[0]
    v = quad(lambda y: inner(y) ** (1 + rho), -14 * np.sqrt(P + 1), 14 * np.sqrt(P + 1), limit=200)[0]
    return -np.log(v)  # nats
E0f = lambda rho, snr: rho / 2 * np.log(1 + snr / (1 + rho))
for rho in (0.5, 1.0): print('C: E0 num %.6f formula %.6f (snr=3)' % (E0_num(rho, 3.0), E0f(rho, 3.0)))
fig, ax = plt.subplots(); rh = np.linspace(0, 1, 2001)
for i, sdb in enumerate((0, 5, 10)):
    snr = 10 ** (sdb / 10); Cb = .5 * lg(1 + snr); x = np.linspace(0.02, 0.999, 200) * Cb
    E = [max(E0f(rh, snr) / np.log(2) - rh * R) for R in x]; ax.plot(x / Cb, E, color='krb'[i], ls=LS[i], label='SNR $=%d$ dB' % sdb)
    if sdb == 10:
        for fr in (0.5, 0.8, 0.9): R = fr * Cb; e = max(E0f(rh, snr) / np.log(2) - rh * R); print(' SNR10dB C=%.4f R=%.2fC=%.4f Er=%.4f n(1e-6)=%.0f' % (Cb, fr, R, e, lg(1e6) / e))
ax.set_xlabel('rate relative to capacity, $R/C$'); ax.set_ylabel('exponent $E_r$ (bit/use)'); ax.legend(loc='upper right')
fs.save(fig, 'ch05_more2_gexp', params=dict(snr_db=[0, 5, 10]))
# ---- D ADC
def Iq(b, snr, sig2=1.0):
    P = snr * sig2; sy = np.sqrt(P + sig2); K = 2 ** b
    def I(L):
        t = np.concatenate(([-np.inf], np.linspace(-L, L, K + 1)[1:-1], [np.inf]))
        x = np.linspace(-7 * np.sqrt(P), 7 * np.sqrt(P), 14001); w = norm.pdf(x, 0, np.sqrt(P)); w = w / w.sum()
        pq = norm.cdf((t[None, 1:] - x[:, None]) / np.sqrt(sig2)) - norm.cdf((t[None, :-1] - x[:, None]) / np.sqrt(sig2))
        pm = w @ pq; Hq = -np.sum(pm * lg(np.maximum(pm, 1e-300))); Hc = -np.sum(w[:, None] * pq * lg(np.maximum(pq, 1e-300))); return Hq - Hc
    Ls = np.linspace(0.5, 5, 46) * sy; v = [I(L) for L in Ls]; j = int(np.argmax(v)); return v[j], Ls[j] / sy
fig, ax = plt.subplots(); bb = np.arange(1, 9)
for i, sdb in enumerate((10, 20, 30)):
    snr = 10 ** (sdb / 10); res = [Iq(b, snr) for b in bb]; ax.plot(bb, [r[0] for r in res], color='krb'[i], ls=LS[i], marker='os^'[i], ms=4, label='SNR $=%d$ dB' % sdb)
    ax.axhline(.5 * lg(1 + snr), color='krb'[i], lw=0.7, ls=':')
    if sdb == 20: print('D: 20dB:', [(b, round(r[0], 3), round(r[1], 2)) for b, r in zip(bb, res)], .5 * lg(1 + snr))
    if sdb == 10: print('D: 10dB:', [(b, round(r[0], 3)) for b, r in zip(bb, res)], .5 * lg(1 + snr))
    if sdb == 30: print('D: 30dB:', [(b, round(r[0], 3)) for b, r in zip(bb, res)], .5 * lg(1 + snr))
ax.set_xlabel('ADC resolution $b$ (bit)'); ax.set_ylabel(r'$\mathrm{I}(X;Q(Y))$ (bit per real use)'); ax.legend(loc='upper left')
fs.save(fig, 'ch05_more2_adc', params=dict(snr_db=[10, 20, 30]))
# ---- E time-varying noise
pi = np.array([.7, .3]); s2 = np.array([.25, 4.]); Pav = 1.0
rate = lambda P1, P2: np.sum(pi * .5 * lg(1 + np.array([P1, P2]) / s2))
P2 = np.linspace(0, 3.3, 400); P1 = (Pav - pi[1] * P2) / pi[0]; ok = P1 >= 0
R = np.array([rate(a, b) for a, b in zip(P1[ok], P2[ok])])
nu = brentq(lambda v: np.sum(pi * np.maximum(v - s2, 0)) - Pav, .25, 20); Pw = np.maximum(nu - s2, 0)
fig, ax = plt.subplots(); ax.plot(P2[ok], R, 'k-'); ax.plot([Pav], [rate(Pav, Pav)], 'ro', label='constant power'); ax.plot([Pw[1]], [rate(*Pw)], 'bs', label='water-filling in time')
ax.set_xlabel('power $P_2$ used in the noisy (burst) state'); ax.set_ylabel('average rate (bit per real use)'); ax.legend(loc='lower center')
fs.save(fig, 'ch05_more2_timewf', params=dict(pi=list(pi), s2=list(s2), P=Pav))
print('E: const %.4f wf %.4f nu=%.4f P=%s ' % (rate(Pav, Pav), rate(*Pw), nu, Pw), ' no-burst:', rate(Pav / pi[0], 0))
