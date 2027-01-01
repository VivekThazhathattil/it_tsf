import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt, LS
from scipy.stats import norm
from scipy.optimize import brentq
from scipy.integrate import trapezoid as trap
lg = np.log2
def h2(p): p = np.clip(p, 1e-300, 1 - 1e-16); return -p * lg(p) - (1 - p) * lg(1 - p)
# ---- A duality / Lagrangian
D = np.linspace(0.02, 0.98, 300); fig, (a1, a2) = plt.subplots(1, 2, figsize=(8.6, 3.3))
a1.plot(D, .5 * lg(1 / D), 'k-', label='$R(D)$, Gaussian $\\sigma^2=1$')
for i, D0 in enumerate((0.1, 0.3, 0.7)):
    R0 = .5 * lg(1 / D0); s = 1 / (2 * D0 * np.log(2)); xx = np.linspace(max(D0 - .25, .02), D0 + .25, 20)
    a1.plot(xx, R0 - s * (xx - D0), color='rbc'[i], ls='--', lw=1, label='tangent, $s=%.2f$' % s); a1.plot([D0], [R0], 'o', color='rbc'[i], ms=4)
a1.set_xlabel('distortion $D$'); a1.set_ylabel('rate $R$ (bit per sample)'); a1.set_ylim(0, 3); a1.legend(loc='upper right', fontsize=8)
Dg = np.linspace(0.01, 0.99, 300); Db = np.linspace(0.005, 0.49, 300)
a2.loglog(Dg, 1 / (2 * Dg * np.log(2)), 'k-', label='Gaussian source, $s=\\frac{1}{2D\\ln 2}$'); a2.loglog(Db, lg((1 - Db) / Db), 'r--', label='fair-bit source, $s=\\log_2\\frac{1-D}{D}$')
a2.set_xlabel('distortion $D$'); a2.set_ylabel('price $s=-\\mathrm{d}R/\\mathrm{d}D$ (bit)'); a2.legend(loc='upper right', fontsize=8)
fig.subplots_adjust(wspace=0.35); fs.save(fig, 'ch07_more2_duality')
print('A: slopes', [1 / (2 * d * np.log(2)) for d in (.1, .3, .7)])
# ---- B MIMO
Hm = np.array([[1, .9], [.9, 1]]); g = np.linalg.svd(Hm, compute_uv=False) ** 2; print('B: g =', g)
def wf(g, P):
    g = np.sort(g)[::-1]
    for m in range(len(g), 0, -1):
        nu = (P + np.sum(1 / g[:m])) / m
        if nu > 1 / g[m - 1]: p = np.maximum(nu - 1 / g, 0); p[m:] = 0; return np.sum(.5 * lg(1 + g * p)), p
snr_db = np.linspace(-10, 35, 200); P = 10 ** (snr_db / 10)
cw = [wf(g, p)[0] for p in P]; ce = [np.sum(.5 * lg(1 + g * p / 2)) for p in P]; ci = [2 * .5 * lg(1 + p / 2) for p in P]; c1 = [.5 * lg(1 + g[0] * p) for p in P]
fig, ax = plt.subplots(); ax.plot(snr_db, cw, 'k-', label='correlated probes, water-filling'); ax.plot(snr_db, ce, 'r--', label='correlated probes, equal split')
ax.plot(snr_db, ci, 'b-.', label='independent probes (identity map)'); ax.plot(snr_db, c1, 'g:', label='strong mode only')
ax.set_xlabel(r'total SNR $P/\sigma^2$ (dB)'); ax.set_ylabel('capacity (bit per use of the pair)'); ax.legend(loc='upper left', fontsize=8)
fs.save(fig, 'ch07_more2_mimo', params=dict(H=Hm.tolist()))
for s in (-10, 0, 10, 20, 30): p = 10 ** (s / 10); print(' %d dB: wf %.3f eq %.3f indep %.3f single %.3f powers %s' % (s, wf(g, p)[0], np.sum(.5 * lg(1 + g * p / 2)), 2 * .5 * lg(1 + p / 2), .5 * lg(1 + g[0] * p), wf(g, p)[1]))
print(' second mode on above P=%.2f (%.2f dB)' % (1 / g[1] - 1 / g[0], 10 * np.log10(1 / g[1] - 1 / g[0])))
# ---- C turbulence spectrum RD
f0, fe, W = 1.0, 300.0, 1000.0; f = np.logspace(-3, np.log10(W), 6000)
S = (1 + (f / f0) ** 2) ** (-5 / 6) * np.exp(-f / fe)  # two-sided PSD shape ((m/s)^2/Hz), one branch
fl = np.concatenate(([0], f)); Sl = np.concatenate(([S[0]], S))
var = 2 * trap(Sl, fl)
def DR(th):
    Dv = 2 * trap(np.minimum(th, Sl), fl); Rv = 2 * trap(np.maximum(0, .5 * lg(Sl / th)), fl); return Dv / var, Rv
ths = np.logspace(-10, np.log10(S.max()), 200); res = np.array([DR(t) for t in ths])
fig, (a1, a2) = plt.subplots(1, 2, figsize=(8.6, 3.3))
th = brentq(lambda t: DR(t)[0] - 0.01, 1e-12, 1.0); a1.loglog(f, S, 'k-', label='spectrum $S(f)$'); a1.axhline(th, color='r', ls='--', label=r'water level $\theta$ ($D=0.01\,\sigma^2$)')
a1.fill_between(f, th * np.ones_like(f), np.maximum(S, th), color='0.85'); a1.set_xlabel('frequency $f$ (Hz)'); a1.set_ylabel(r'PSD $S(f)$ (arb. units)'); a1.set_ylim(1e-8, 3); a1.legend(loc='lower left', fontsize=8)
fcut = f[np.argmax(S < th)]; print('C: var=%.3f theta(1%%)=%.3g fcut=%.1f Hz R=%.1f bit/s' % (var, th, fcut, DR(th)[1]))
a2.semilogx(res[:, 0], res[:, 1], 'k-', label='Gaussian-process $R(D)$'); a2.semilogx(res[:, 0], 2 * W * .5 * lg(1 / res[:, 0]), 'r--', label='white spectrum, same $\\sigma^2$')
a2.set_xlim(1e-6, 1); a2.set_ylim(0, 4e4); a2.set_xlabel(r'$D/\sigma^2$'); a2.set_ylabel('rate $R$ (bit/s)'); a2.legend(loc='upper right', fontsize=8)
fig.subplots_adjust(wspace=0.35); fs.save(fig, 'ch07_more2_spectrum', params=dict(f0=f0, f_eta=fe, W=W))
for dd in (1e-1, 1e-2, 1e-3, 1e-4):
    t = brentq(lambda t: DR(t)[0] - dd, 1e-14, 1.0); r = DR(t)[1]; print('  D/var=%g: R=%.0f bit/s white=%.0f  fcut=%.1f' % (dd, r, 2 * W * .5 * lg(1 / dd), f[np.argmax(S < t)]))
# ---- D ADC loading
from scipy.integrate import quad
def sqnr(b, k, dist):
    pdf = (lambda x: norm.pdf(x)) if dist == 'g' else (lambda x: np.exp(-np.sqrt(2) * abs(x)) / np.sqrt(2))
    sd = 1.0; K = 2 ** b; dl = 2 * k / K; lev = -k + dl * (np.arange(K) + .5); Dist = 0.
    for i, c in enumerate(lev):
        lo = -np.inf if i == 0 else c - dl / 2; hi = np.inf if i == K - 1 else c + dl / 2
        lo2 = max(lo, -40); hi2 = min(hi, 40); Dist += quad(lambda x: (x - c) ** 2 * pdf(x), lo2, hi2, limit=100)[0]
    return -10 * np.log10(Dist)
ks = np.linspace(1, 8, 71); fig, ax = plt.subplots(); out = {}
for i, (b, dist) in enumerate([(6, 'g'), (6, 'l'), (8, 'g'), (8, 'l')]):
    v = [sqnr(b, k, dist) for k in ks]; j = int(np.argmax(v)); out[(b, dist)] = (ks[j], v[j])
    ax.plot(ks, v, color='kbrg'[i], ls=LS[i], label='$b=%d$, %s' % (b, 'Gaussian' if dist == 'g' else 'Laplace')); ax.plot([ks[j]], [v[j]], 'o', color='kbrg'[i], ms=4)
print('D:', {k: (round(a, 2), round(b, 2)) for k, (a, b) in out.items()}, ' 6.02b:', 6.02 * 6, 6.02 * 8)
ax.set_xlabel('clipping level $k$ (in units of the standard deviation $\\sigma$)'); ax.set_ylabel('SQNR (dB)'); ax.legend(loc='upper left', fontsize=8); ax.set_ylim(15, 55)
fs.save(fig, 'ch07_more2_loading')
# ---- E Shannon lower bound / BA for uniform source
N = 300; xs = np.linspace(-np.sqrt(3), np.sqrt(3), N); px = np.ones(N) / N; dmat = (xs[:, None] - xs[None, :]) ** 2
def ba(s, it=400):
    q = np.ones(N) / N
    for _ in range(it):
        A = q[None, :] * np.exp(-s * dmat); A /= A.sum(1, keepdims=True); q = px @ A
    A = q[None, :] * np.exp(-s * dmat); A /= A.sum(1, keepdims=True)
    Dv = np.sum(px[:, None] * A * dmat); Rv = np.sum(px[:, None] * A * lg(np.maximum(A, 1e-300) / q[None, :])); return Dv, Rv
ss = np.logspace(-1, 3.0, 40); pts = np.array([ba(s) for s in ss]); hU = lg(2 * np.sqrt(3))
Dd = np.linspace(.003, 1, 300); slb = hU - .5 * lg(2 * np.pi * np.e * Dd)
fig, ax = plt.subplots(); ax.plot(pts[:, 0], pts[:, 1], 'k-', label='$R(D)$ (Blahut--Arimoto, uniform source)'); ax.plot(Dd, np.maximum(slb, 0), 'r--', label='Shannon lower bound')
ax.plot(Dd, np.maximum(.5 * lg(1 / Dd), 0), 'b-.', label='Gaussian upper bound'); ax.set_xscale('log'); ax.set_xlim(3e-3, 1); ax.set_ylim(0, 4.5)
ax.set_xlabel('distortion $D$ (variance $\\sigma^2=1$)'); ax.set_ylabel('rate (bit per sample)'); ax.legend(loc='upper right', fontsize=8)
fs.save(fig, 'ch07_more2_slb', params=dict(N=N))
print('E: h=%.4f' % hU)
for dd in (0.4, 0.1, 0.03, 0.01):
    j = np.argmin(abs(pts[:, 0] - dd)); print('  D=%.3f R=%.4f slb=%.4f gauss=%.4f' % (pts[j, 0], pts[j, 1], hU - .5 * lg(2 * np.pi * np.e * pts[j, 0]), .5 * lg(1 / pts[j, 0])))
