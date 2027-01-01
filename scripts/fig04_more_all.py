import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt, LS
from scipy.stats import binom
from scipy.special import xlogy
lg = np.log2
def h2(p): p = np.clip(p, 1e-15, 1 - 1e-15); return -p * lg(p) - (1 - p) * lg(1 - p)
def Dkl(P, Q): return np.sum(xlogy(P, P / np.where(Q > 0, Q, 1)) , axis=-1) / np.log(2)
def ba(W, it=300, tol=None):
    k = W.shape[0]; p = np.ones(k) / k; lo = []; up = []
    for _ in range(it):
        q = p @ W; d = np.array([Dkl(W[x], q) for x in range(k)])
        lo.append(p @ d); up.append(d.max())
        p = p * 2 ** d; p /= p.sum()
    return p, np.array(lo), np.array(up)
# ---- KKT figure: 3 inputs, input 2 unused
W = np.array([[.9, .1], [.1, .9], [.6, .4]])
p, lo, up = ba(W, 200); q = p @ W; d = np.array([Dkl(W[x], q) for x in range(3)]); C = lo[-1]
print('KKT', p, C, d)
fig, ax = plt.subplots(figsize=(4.4, 3.0))
ax.bar([0, 1, 2], d, color=['k', 'r', 'b'], width=0.5); ax.axhline(C, color='g', ls='--', label=r'$C=%.3f$ bit' % C)
ax.set_xticks([0, 1, 2]); ax.set_xticklabels(['$x=0$', '$x=1$', '$x=2$']); ax.set_ylabel(r'$D(P_x\,\|\,P_Y^*)$ (bit)'); ax.set_ylim(0, 0.7); ax.legend(loc='upper right')
fs.save(fig, 'ch04_more_kkt', params=dict(W=W.tolist(), p_opt=p.tolist(), C=float(C)))
# ---- Blahut-Arimoto convergence
Wz = np.array([[1, 0], [.5, .5]]); Wt = np.array([[.9, .1, 0], [.1, .8, .1], [0, .3, .7]])
fig, ax = plt.subplots(figsize=(4.8, 3.2))
for i, (W_, lab, c) in enumerate([(Wz, 'Z-channel', 'k'), (Wt, 'ternary channel', 'r')]):
    p, lo, up = ba(W_, 60); print(lab, p, lo[-1])
    ax.semilogy(np.arange(1, 61), up - lo, c, ls=LS[i], label=lab)
ax.set_xlabel('iteration $t$'); ax.set_ylabel('gap $U_t-I_t$ (bit)'); ax.legend(); ax.set_ylim(1e-12, 1)
fs.save(fig, 'ch04_more_ba', params=dict(iters=60))
# ---- capacity-cost
pp = np.linspace(1e-6, 1 - 1e-6, 20001)
def Ibsc(p, d=.1): return h2(p * (1 - d) + (1 - p) * d) - h2(d)
def Ibec(p, e=.2): return (1 - e) * h2(p)
def Iz(p, a=.5): return h2(p * (1 - a)) - p * h2(a)   # P(1)=p, 1->0 w.p. a
fig, ax = plt.subplots(figsize=(4.8, 3.2)); B = np.linspace(0, 1, 401)
for i, (f, lab, c) in enumerate([(Ibsc, 'BSC(0.1)', 'k'), (Ibec, 'BEC(0.2)', 'r'), (Iz, 'Z-channel (0.5)', 'b')]):
    v = f(pp); cm = np.maximum.accumulate(v); Cb = np.interp(B, pp, cm)
    ax.plot(B, Cb, c, ls=LS[i], label=lab); k = v.argmax(); ax.plot(pp[k], v[k], c + 'o', ms=4); print(lab, pp[k], v[k])
ax.set_xlabel('allowed mean cost $B$'); ax.set_ylabel('$C(B)$ (bit/use)'); ax.legend(loc='lower right')
fs.save(fig, 'ch04_more_cost', params=dict(note='C(B)=max_{p<=B} I(p), concavity => running max'))
# ---- RCU
def rcu(n, R, d=.11):
    k = np.arange(n + 1); F = np.logaddexp.accumulate(binom.logpmf(k, n, .5))/np.log(2); w = binom.pmf(k, n, d)
    with np.errstate(divide='ignore'): ex = np.minimum(n * R + F, 0)
    return np.sum(w * 2.0 ** ex)
Rs = np.linspace(.2, .6, 201); fig, axs = plt.subplots(1, 2, figsize=(7.6, 3.2))
for i, n in enumerate([50, 100, 200, 400, 1000]):
    axs[0].semilogy(Rs, [max(rcu(n, R), 1e-12) for R in Rs], fs.C['krbcm'[i]], ls=LS[i], label='$n=%d$' % n)
Cc = 1 - h2(.11); axs[0].axvline(Cc, color='g', ls=':'); axs[0].set_xlabel('rate $R$ (bit/use)'); axs[0].set_ylabel('union bound on $P_e$'); axs[0].legend(loc='lower left'); axs[0].set_ylim(1e-9, 2)
ns = np.unique(np.round(np.logspace(1.3, 3.5, 40)).astype(int)); Rm = []
for n in ns:
    lo_, hi_ = 0., 1.
    for _ in range(40):
        m = (lo_ + hi_) / 2
        if rcu(n, m) <= 1e-3: lo_ = m
        else: hi_ = m
    Rm.append(lo_)
axs[1].semilogx(ns, Rm, 'k'); axs[1].axhline(Cc, color='g', ls=':', label='$C=%.3f$' % Cc); axs[1].set_xlabel('blocklength $n$'); axs[1].set_ylabel('largest $R$ with bound $\\leq 10^{-3}$'); axs[1].legend(loc='lower right')
print('RCU rate at n=1000', Rm[np.argmin(abs(ns - 1000))], 'C', Cc)
fs.save(fig, 'ch04_more_rcu', params=dict(delta=.11))
# ---- Hamming(7,4)
d = np.logspace(-3, np.log10(.3), 200); Ph = 1 - (1 - d) ** 7 - 7 * d * (1 - d) ** 6; Pu = 1 - (1 - d) ** 4
rng = np.random.default_rng(1); G = np.array([[1,0,0,0,1,1,0],[0,1,0,0,1,0,1],[0,0,1,0,0,1,1],[0,0,0,1,1,1,1]]); Hm = np.array([[1,1,0,1,1,0,0],[1,0,1,1,0,1,0],[0,1,1,1,0,0,1]])
dd = .1; N = 200000; u = rng.integers(0, 2, (N, 4)); c = u @ G % 2; e = (rng.random((N, 7)) < dd).astype(int); s = (c ^ e) @ Hm.T % 2
col = (Hm.T @ (2 ** np.arange(2, -1, -1))); synd = s @ (2 ** np.arange(2, -1, -1)); fl = np.zeros((N, 7), int)
for j in range(7): fl[synd == col[j], j] = 1
err = ((c ^ e ^ fl) != c).any(1).mean(); print('MC', err, 'formula', 1 - .9 ** 7 - 7 * .1 * .9 ** 6)
Pr = np.array([rcu(7, np.log2(16) / 7, x) for x in d]); ds = 0.0
from scipy.optimize import brentq
dstar = brentq(lambda x: 1 - h2(x) - 4 / 7, 1e-6, .49); print('delta*', dstar)
fig, ax = plt.subplots(figsize=(4.8, 3.2))
ax.loglog(d, Pu, 'k', ls=LS[0], label='uncoded 4 bits'); ax.loglog(d, Ph, 'r', ls=LS[1], label='Hamming (7,4)'); ax.axvline(dstar, color='g', ls=':'); ax.set_xlabel('flip probability $\\delta$'); ax.set_ylabel('block error probability'); ax.legend(loc='lower right'); ax.set_ylim(1e-6, 1)
fs.save(fig, 'ch04_more_hamming', params=dict(dstar=float(dstar), mc_err_at_0p1=float(err)))
# ---- compound
dl = np.linspace(0, .5, 501); fig, ax = plt.subplots(figsize=(4.8, 3.2)); ax.plot(dl, 1 - h2(dl), 'k', label='$C(\\delta)=1-h_b(\\delta)$')
R0 = 1 - h2(.11); ax.axhline(R0, color='r', ls='--', label='code rate $R_0=%.3f$' % R0); ax.fill_between(dl[dl <= .11], 0, 1 - h2(dl[dl <= .11]), color='0.9')
ax.axvline(.11, color='g', ls=':'); ax.set_xlabel('true flip probability $\\delta$'); ax.set_ylabel('bit/use'); ax.legend(loc='upper right')
fs.save(fig, 'ch04_more_compound', params=dict(R0=float(R0)))
