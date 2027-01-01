"""Figures for chapter 22 (part b): model selection, complexity, universal prediction, online learning."""
import numpy as np, sys, os, zlib, lzma
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
from figstyle import plt, LS
from scipy import stats
from scipy.special import gammaln, logsumexp
rng = np.random.default_rng(23)

# ---- polynomial MDL/AIC/BIC
n = 40; x = np.linspace(-1, 1, n); sig = 0.15
f = lambda x: 0.5 + x - 1.5 * x ** 3
y = f(x) + rng.normal(0, sig, n); degs = np.arange(0, 11)
AIC, BIC, RSS = [], [], []
fig, ax = plt.subplots(figsize=(4.8, 3.3)); xx = np.linspace(-1, 1, 300)
for d in degs:
    A = np.vander(x, d + 1); co = np.linalg.lstsq(A, y, rcond=None)[0]; rss = ((A @ co - y) ** 2).sum(); RSS.append(rss)
    k = d + 2  # coefficients + variance
    nll = 0.5 * n * np.log(2 * np.pi * rss / n) + 0.5 * n
    AIC.append(2 * nll + 2 * k); BIC.append(2 * nll + k * np.log(n))
    if d in (1, 3, 10): ax.plot(xx, np.polyval(co, xx), {1: 'b--', 3: 'k-', 10: 'r-.'}[d], label=f'degree {d}')
ax.plot(x, y, 'ko', ms=3, mfc='none'); ax.plot(xx, f(xx), color='0.6', lw=3, alpha=0.5, label='truth', zorder=0)
ax.set_xlabel('$x$'); ax.set_ylabel('$y$'); ax.legend(fontsize=8); ax.set_ylim(-2.5, 3)
fs.save(fig, 'ch22_polyfit', params=dict(n=n, sigma=sig))
AIC, BIC, RSS = map(np.array, (AIC, BIC, RSS))
fig, ax = plt.subplots(figsize=(4.8, 3.3))
ax.plot(degs, 2 * (0.5 * n * np.log(2 * np.pi * RSS / n) + 0.5 * n), 'k-o', ms=3, label='$-2\\log L$ (fit only)')
ax.plot(degs, AIC, 'r--s', ms=3, label='AIC'); ax.plot(degs, BIC, 'b-.^', ms=3, label='BIC (two-part MDL)')
ax.plot(degs[AIC.argmin()], AIC.min(), 'ro', ms=9, mfc='none'); ax.plot(degs[BIC.argmin()], BIC.min(), 'bo', ms=9, mfc='none')
ax.set_xlabel('polynomial degree'); ax.set_ylabel('criterion value'); ax.legend(fontsize=8)
fs.save(fig, 'ch22_aicbic', params=dict(n=n))
print('AIC min deg', degs[AIC.argmin()], 'BIC min deg', degs[BIC.argmin()], 'RSS', RSS[:5].round(3))
print('AIC', AIC.round(1)); print('BIC', BIC.round(1))

# ---- POD / PPCA
d, N = 64, 400; modes = [4.0, 2.5, 1.5]  # std of 3 modes; noise std 0.3
Wm = np.linalg.qr(rng.normal(size=(d, 3)))[0]
Xs = (rng.normal(size=(N, 3)) * modes) @ Wm.T + 0.3 * rng.normal(size=(N, d)); Xs -= Xs.mean(0)
lam = np.linalg.svd(Xs, compute_uv=False) ** 2 / N
def ppca_bic(lam, k, N):
    d = len(lam); s2 = lam[k:].mean() if k < d else 1e-12
    ll = -0.5 * N * (d * np.log(2 * np.pi) + np.log(lam[:k]).sum() + (d - k) * np.log(s2) + d)
    m = d * k - k * (k - 1) / 2 + 1 + d
    return ll, -2 * ll + m * np.log(N), -2 * ll + 2 * m
ks = np.arange(0, 15); bics = np.array([ppca_bic(lam, k, N)[1] for k in ks]); aics = np.array([ppca_bic(lam, k, N)[2] for k in ks])
fig, axs = plt.subplots(1, 2, figsize=(8.0, 3.1))
axs[0].semilogy(np.arange(1, d + 1), lam, 'ko', ms=3); axs[0].set_xlabel('mode index $k$'); axs[0].set_ylabel('POD eigenvalue $\\lambda_k$ (energy)')
cum = np.cumsum(lam) / lam.sum()
axs[1].plot(ks, bics - bics.min(), 'b-.^', ms=3, label='BIC'); axs[1].plot(ks, aics - aics.min(), 'r--s', ms=3, label='AIC')
axs[1].set_ylim(-20, 600); axs[1].set_xlabel('number of retained modes $k$'); axs[1].set_ylabel('criterion minus its minimum'); axs[1].legend()
fs.save(fig, 'ch22_podselect', params=dict(d=d, N=N))
print('POD: BIC k', ks[bics.argmin()], 'AIC k', ks[aics.argmin()], 'first 6 lam', lam[:6].round(3), 'tail', lam[3:6].round(3), 'modes for 99%', (cum < 0.99).sum() + 1, 'for 95%', (cum < 0.95).sum() + 1, 'true noise var .09 energy frac in 3', cum[2])

# ---- compression demos
import math
N8 = 100000
def sz(b): return len(lzma.compress(b, preset=9)) * 8 / len(b) / 8
rb = rng.integers(0, 2, N8).astype(np.uint8); rbytes = np.packbits(rb).tobytes()
per = np.packbits(np.tile([1, 0, 1, 1, 0, 0, 1, 0], N8 // 8)).tobytes()
biased = np.packbits((rng.random(N8) < 0.1).astype(np.uint8)).tobytes()
for nm, b in [('fair coin', rbytes), ('periodic', per), ('p=0.1', biased)]:
    print('lzma', nm, len(b), len(lzma.compress(b, preset=9)), 'bits/symbol', len(lzma.compress(b, preset=9)) * 8 / N8)
print('H(0.1)=', -(0.1 * np.log2(0.1) + 0.9 * np.log2(0.9)))

# ---- logistic map: block-entropy rate vs Lyapunov exponent
rs = np.linspace(3.5, 4.0, 201); Nn = 400000; L = 10
xv = np.full(rs.shape, 0.3123)
for _ in range(2000): xv = rs * xv * (1 - xv)
bits = np.empty((Nn, len(rs)), dtype=np.uint8); lsum = np.zeros(len(rs))
for t in range(Nn):
    xv = rs * xv * (1 - xv); bits[t] = xv > 0.5; lsum += np.log(np.abs(rs * (1 - 2 * xv)) + 1e-300)
lam_ = lsum / Nn
def blockH(b, Lw):
    code = np.zeros(len(b) - Lw + 1, dtype=np.int64)
    for j in range(Lw): code = 2 * code + b[j:len(b) - Lw + 1 + j]
    p = np.bincount(code, minlength=2 ** Lw) / len(code); p = p[p > 0]; return -(p * np.log2(p)).sum()
h_blk = np.array([blockH(bits[:, i], L) - blockH(bits[:, i], L - 1) for i in range(len(rs))])
fig, ax = plt.subplots(figsize=(5.4, 3.4))
ax.plot(rs, np.maximum(lam_, 0) / np.log(2), 'k-', lw=0.9, label=r'$\max(\lambda,0)/\ln 2$ (Lyapunov exponent, bits/step)')
ax.plot(rs, h_blk, 'r.', ms=3.5, label='block-entropy rate of the symbol sequence')
ax.set_xlabel('logistic-map parameter $r$'); ax.set_ylabel('bits per iteration'); ax.legend(fontsize=8, loc='upper left')
fs.save(fig, 'ch22_logistic', params=dict(N=Nn, L=L))
i4 = -1; i36 = np.argmin(abs(rs - 3.6)); i38 = np.argmin(abs(rs - 3.8)); i3857 = np.argmin(abs(rs - 3.83))
print('logistic r=4: lam/ln2', lam_[i4] / np.log(2), 'h', h_blk[i4]); 
for rr in (3.5, 3.6, 3.7, 3.8, 3.83, 3.9, 3.95):
    k_ = np.argmin(abs(rs - rr)); print(rr, rs[k_], 'lam/ln2', lam_[k_] / np.log(2), 'h', h_blk[k_])
print('max |h - max(lam,0)/ln2|', np.abs(h_blk - np.maximum(lam_, 0) / np.log(2)).max())

# ---- KT regret
def logKT(n1, n0): return gammaln(n1 + .5) + gammaln(n0 + .5) - gammaln(.5) * 2 - gammaln(n1 + n0 + 1)  # nats; Gamma(1/2)^2=pi
def regret_bits(n, k):
    kk = np.asarray(k, float); mle = np.where((kk == 0) | (kk == n), 0.0, kk * np.log(np.maximum(kk, 1) / n) + (n - kk) * np.log(np.maximum(n - kk, 1) / n))
    return (mle - logKT(kk, n - kk)) / np.log(2)
ns = np.unique(np.logspace(0, 4, 60).astype(int))
worst = [regret_bits(n, np.arange(n + 1)).max() for n in ns]
t3 = [regret_bits(n, np.round(0.3 * n)) for n in ns]; t5 = [regret_bits(n, np.round(0.5 * n)) for n in ns]
fig, ax = plt.subplots(figsize=(5.0, 3.4))
ax.semilogx(ns, worst, 'k-', label='worst case over all sequences'); ax.semilogx(ns, t5, 'r--', label='sequence with 50\\% ones'); ax.semilogx(ns, t3, 'b-.', label='sequence with 30\\% ones')
ax.semilogx(ns, 0.5 * np.log2(ns) + 1, 'g:', label=r'bound $\frac{1}{2}\log_2 n+1$')
ax.set_xlabel('sequence length $n$'); ax.set_ylabel('KT regret (bits)'); ax.legend(fontsize=8)
fs.save(fig, 'ch22_ktregret', params={})
print('KT worst n=10,100,1000,10000', [regret_bits(n, np.arange(n + 1)).max() for n in (10, 100, 1000, 10000)], 'bound', [0.5 * np.log2(n) + 1 for n in (10, 100, 1000, 10000)])
print('KT P(0^10)', np.exp(logKT(0, 10)), 'seq 0,1,1,1: ', np.exp(logKT(3, 1)))
# KT sequential check
print('KT prob of 0111: ', (0.5 / 1) * (0.5 / 2) * (1.5 / 3) * (2.5 / 4))

# ---- CTW
def ctw_codelength(seq, D):
    nodes = {}  # context tuple (most recent first) -> [a,b,logPe,logPw]
    total = []; cum = 0.0
    hist = [0] * D  # pad zeros
    for t, s in enumerate(seq):
        ctx = tuple(hist[::-1][:D]) if D else ()  # most recent first
        path = [ctx[:j] for j in range(D + 1)]
        for j in range(D, -1, -1):
            nd = nodes.setdefault(path[j], [0, 0, 0.0, 0.0])
            a, b = nd[0], nd[1]
            nd[2] += np.log(((b if s else a) + .5) / (a + b + 1.)); nd[1 if s else 0] += 1
            if j == D: nd[3] = nd[2]
            else:
                ch = 0.0
                for c in (0, 1):
                    cn = nodes.get(path[j] + (c,)); ch += cn[3] if cn else 0.0
                nd[3] = np.logaddexp(np.log(.5) + nd[2], np.log(.5) + ch)
        new = nodes[()][3]; total.append(-(new - cum) / np.log(2)); cum = new
        hist.append(s)
    return np.array(total)
T = 20000
tab = {(0, 0): 0.9, (0, 1): 0.6, (1, 0): 0.3, (1, 1): 0.1}  # P(next=1 | x_{t-1}, x_{t-2})? keyed by (x_{t-2}, x_{t-1})
seq = [0, 0]
for t in range(T): seq.append(int(rng.random() < tab[(seq[-2], seq[-1])]))
seq = seq[2:]
hh = lambda p: -(p * np.log2(p) + (1 - p) * np.log2(1 - p))
# stationary distribution of 4-state chain
P = np.zeros((4, 4)); 
for a in (0, 1):
    for b in (0, 1):
        for c in (0, 1): P[2 * a + b, 2 * b + c] = tab[(a, b)] if c else 1 - tab[(a, b)]
w, v = np.linalg.eig(P.T); pi_ = np.real(v[:, np.argmin(abs(w - 1))]); pi_ /= pi_.sum()
Hrate = sum(pi_[2 * a + b] * hh(tab[(a, b)]) for a in (0, 1) for b in (0, 1))
curves = {D_: ctw_codelength(seq, D_) for D_ in (0, 1, 2, 3, 6)}
fig, ax = plt.subplots(figsize=(5.2, 3.4)); tt = np.arange(1, T + 1)
for (D_, cl), c, ls in zip(curves.items(), 'kbrcm', LS):
    if D_ == 0: nm = 'KT, no context (depth 0)'
    else: nm = f'CTW, depth {D_}'
    ax.semilogx(tt, np.cumsum(cl) / tt, color=c, ls=ls, label=nm)
ax.axhline(Hrate, color='g', ls=':', lw=1.5, label=f'entropy rate {Hrate:.3f}')
ax.set_xlabel('number of symbols $t$'); ax.set_ylabel('bits per symbol so far'); ax.legend(fontsize=8); ax.set_ylim(0.5, 1.02)
fs.save(fig, 'ch22_ctw', params=dict(T=T))
print('CTW H', Hrate, {D_: float(np.mean(cl)) for D_, cl in curves.items()}, 'first 200 avg D2', curves[2][:200].mean(), 'D6', curves[6][:200].mean(), 'pi', pi_)

# ---- Bayes mixture of experts, log loss
Tn = 600; ps = np.array([0.2, 0.5, 0.8]); fig, ax = plt.subplots(figsize=(5.0, 3.3))
for rep, (ptrue, c, ls) in enumerate([(0.8, 'k', '-'), (0.65, 'r', '--'), (0.35, 'b', '-.')]):
    yb = rng.random(Tn) < ptrue
    lp = np.array([np.where(yb, np.log2(p), np.log2(1 - p)) for p in ps])  # (3,T) log prob of each expert
    cum_e = np.cumsum(lp, 1); mix = np.logaddexp.reduce(cum_e * np.log(2) + np.log(1 / 3), axis=0) / np.log(2)
    ax.plot(np.arange(1, Tn + 1), cum_e.max(0) - mix, color=c, ls=ls, label=f'true $p={ptrue}$')
ax.axhline(np.log2(3), color='g', ls=':', label=r'bound $\log_2 3$'); ax.set_xlabel('round $t$'); ax.set_ylabel('regret to best expert (bits)'); ax.legend(fontsize=8)
fs.save(fig, 'ch22_mixture', params=dict(experts=ps.tolist()))

# ---- Hedge
Nx, Tm, reps = 10, 5000, 40; eta = np.sqrt(8 * np.log(Nx) / Tm); regs = np.zeros((reps, Tm))
for r_ in range(reps):
    pbad = np.full(Nx, 0.5); pbad[0] = 0.42
    L = (rng.random((Tm, Nx)) < pbad).astype(float); cl = np.zeros(Nx); wts = np.zeros(Tm)
    for t in range(Tm):
        w_ = np.exp(-eta * (cl - cl.min())); w_ /= w_.sum(); wts[t] = w_ @ L[t]; cl += L[t]
    regs[r_] = np.cumsum(wts) - np.minimum.accumulate(np.zeros(1))[0] - np.cumsum(L, 0).min(1)
tt = np.arange(1, Tm + 1)
fig, ax = plt.subplots(figsize=(5.0, 3.3)); ax.plot(tt, regs.mean(0), 'k-', label='Hedge, average over 40 runs'); ax.fill_between(tt, regs.min(0), regs.max(0), color='0.85', label='range')
ax.plot(tt, np.sqrt(tt / Tm * Tm * np.log(Nx) / 2), 'r--', label=r'bound $\sqrt{(T/2)\ln N}$ (fixed $T$ tuning)', lw=1)
ax.set_xlabel('round $t$'); ax.set_ylabel('regret'); ax.legend(fontsize=8)
fs.save(fig, 'ch22_hedge', params=dict(N=Nx, T=Tm))
print('Hedge final reg mean', regs.mean(0)[-1], 'bound', np.sqrt(Tm * np.log(Nx) / 2))

# ---- cross-entropy vs MSE gradient
z = np.linspace(-8, 8, 400); s = 1 / (1 + np.exp(-z))
fig, axs = plt.subplots(1, 2, figsize=(8.0, 3.1))
axs[0].plot(z, -np.log(s), 'k-', label='cross-entropy $-\\ln\\sigma(z)$'); axs[0].plot(z, (1 - s) ** 2, 'r--', label='squared error $(1-\\sigma(z))^2$')
axs[0].set_xlabel('logit $z$ (true label $y=1$)'); axs[0].set_ylabel('loss'); axs[0].set_ylim(0, 3); axs[0].legend(fontsize=8)
axs[1].plot(z, -(1 - s), 'k-', label='cross-entropy'); axs[1].plot(z, -2 * (1 - s) * s * (1 - s), 'r--', label='squared error')
axs[1].set_xlabel('logit $z$ (true label $y=1$)'); axs[1].set_ylabel(r'gradient $\partial\,\mathrm{loss}/\partial z$'); axs[1].legend(fontsize=8)
fs.save(fig, 'ch22_cegrad', params={})
