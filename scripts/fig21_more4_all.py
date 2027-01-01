import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
from figstyle import plt
from scipy.special import betainc
from scipy.stats import norm, beta as betad
rng = np.random.default_rng(4)
# ---- Q1: Elias gamma/delta
N = 1 << 20; n = np.arange(1, N+1); L = np.floor(np.log2(n)).astype(int)
lg = 2*L+1; Ld = np.floor(np.log2(L+1)).astype(int); ld = L+2*Ld+1
print('Kraft gamma', (2.0**-lg).sum(), 'delta', (2.0**-ld).sum())
def ent(p): p = p[p > 0]; return -(p*np.log2(p)).sum()
res = {}
for name, p in (('geo10', None), ('geo100', None), ('zipf2', None), ('zipf1.5', None)):
    if name.startswith('geo'):
        m = float(name[3:]); th = 1-1/m; p = (1-th)*th**(n-1)
    else:
        a = float(name[4:]); p = n**-a; p /= p.sum()
    res[name] = (ent(p), (p*lg).sum(), (p*ld).sum())
    print(name, 'H %.3f gamma %.3f delta %.3f' % res[name])
# Golomb-Rice for geometric mean m: optimum b ~ log2 m ; compute best Rice
for m in (10, 100):
    th = 1-1/m; p = (1-th)*th**(n-1); best = min(((p*((n-1)//2**k+1+k)).sum(), k) for k in range(0, 12)); print('rice', m, best)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
nn = np.arange(1, 129)
ax[0].step(nn, lg[:128], 'k-', where='post', label='Elias gamma'); ax[0].step(nn, ld[:128], 'r--', where='post', label='Elias delta')
ax[0].plot(nn, 2*np.log2(nn)+1, 'b:', label=r'$2\log_2 n+1$'); ax[0].set_xscale('log', base=2); ax[0].set_xlabel('integer $n$'); ax[0].set_ylabel('codeword length (bit)'); ax[0].legend()
labs = ['geo 10', 'geo 100', 'Zipf 2', 'Zipf 1.5']; x = np.arange(4); w = .25
for i, (c, key) in enumerate(zip('krb', range(3))):
    ax[1].bar(x+(i-1)*w, [res[k][key] for k in res], w, color=c, label=['entropy', 'gamma', 'delta'][i], edgecolor='k')
ax[1].set_xticks(x); ax[1].set_xticklabels(labs); ax[1].set_ylabel('mean length (bit per integer)'); ax[1].legend()
fig.tight_layout(); fs.save(fig, 'ch21_more4_elias')
# ---- Q2: random linear code, rank over GF(2)
def rank_gf2(rows):
    r = 0; rows = list(rows)
    for bit in range(K):
        piv = None
        for i in range(r, len(rows)):
            if rows[i] >> bit & 1: piv = i; break
        if piv is None: continue
        rows[r], rows[piv] = rows[piv], rows[r]
        for i in range(len(rows)):
            if i != r and rows[i] >> bit & 1: rows[i] ^= rows[r]
        r += 1
    return r
K = 32; eps = np.arange(0, 11); T = 15000; fail = []
for e in eps:
    f = 0
    for _ in range(T if e < 8 else 20000):
        rows = [int(x) for x in rng.integers(0, 1 << K, size=K+e, dtype=np.int64)]
        f += rank_gf2(rows) < K
    fail.append(f/(T if e < 8 else 20000))
fail = np.array(fail)
exact = np.array([1-np.prod(1-2.0**(np.arange(K)-(K+e))) for e in eps])
print('eps', eps); print('sim', fail); print('exact', exact); print('2^-e', 2.0**-eps)
fig, ax = plt.subplots(figsize=(5.2, 3.3))
ax.semilogy(eps, exact, 'k-', label='exact formula'); ax.semilogy(eps[fail > 0], fail[fail > 0], 'ro', mfc='none', label='simulation ($k=32$)')
ax.semilogy(eps, 2.0**-eps, 'b--', label=r'$2^{-\varepsilon}$'); ax.set_xlabel(r'extra symbols $\varepsilon=m-k$'); ax.set_ylabel('decoding failure probability'); ax.legend()
fig.tight_layout(); fs.save(fig, 'ch21_more4_rlc', params=dict(k=K))
# ---- Q3: sphere packing
snr = 10.; P = snr; Nn = 1.
import mpmath as mp
def rate_n(k, s_): return float(-(mp.log(mp.mpf(.5)*mp.betainc((k-1)/mp.mpf(2), mp.mpf(.5), 0, 1/(1+mp.mpf(s_)), regularized=True))/mp.log(2))/k)
def cap(nd, snr):  # P(random point on sphere radius sqrt(nP) lies within sqrt(nN) of y with |y|^2=n(P+N))
    c2 = snr/(1+snr); return np.exp(betad.logcdf(1-c2, (nd-1)/2, .5))*0.5
nd = np.unique(np.round(np.logspace(np.log10(2), np.log10(2000), 60)).astype(int)); rate = np.array([rate_n(k, snr) for k in nd])

for s_ in (1., 10.): print('snr', s_, 'C', .5*np.log2(1+s_), [round(rate_n(k, s_), 4) for k in (10, 100, 1000, 2000)])
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
for nd_, c, ls in ((2, 'k', '-'), (10, 'r', '--'), (100, 'b', '-.'), (1000, 'c', ':')):
    z = rng.standard_normal((20000, nd_)); r = (z**2).sum(1)/nd_
    ax[0].hist(r, bins=np.linspace(0, 3, 121), density=True, histtype='step', color=c, ls=ls, label='$n=%d$' % nd_)
ax[0].set_xlim(0, 3); ax[0].set_ylim(0, 8); ax[0].set_xlabel(r'$|z|^2/(nN)$'); ax[0].set_ylabel('probability density'); ax[0].legend()
for s_, c, ls in ((10., 'k', '-'), (1., 'r', '--')):
    ax[1].plot(nd, [rate_n(k, s_) for k in nd], c+ls, label='SNR $=%g$' % s_)
    ax[1].axhline(.5*np.log2(1+s_), color=c, ls=':', lw=.8)
ax[1].set_xscale('log'); ax[1].set_xlabel('dimension $n$'); ax[1].set_ylabel(r'$-\frac{1}{n}\log_2p_{\rm conf}$ (bit)'); ax[1].legend(loc='center right')
fig.tight_layout(); fs.save(fig, 'ch21_more4_sphere')
# ---- Q4: mismatch
edges = np.arange(-4, 4.01, .5); 
def pmf(s):
    c = norm.cdf(edges/s); p = np.diff(c); p[0] += c[0]; p[-1] += 1-c[-1]; return p
import heapq
def huff(p):
    h = [(pi, i, [i]) for i, pi in enumerate(p)]; heapq.heapify(h); ln = np.zeros(len(p)); cnt = len(p)
    while len(h) > 1:
        a = heapq.heappop(h); b = heapq.heappop(h)
        for i in a[2]+b[2]: ln[i] += 1
        heapq.heappush(h, (a[0]+b[0], cnt, a[2]+b[2])); cnt += 1
    return ln
Pd = pmf(1.); Ld_ = huff(Pd); print('design: H %.3f huff %.3f' % (ent(Pd), (Pd*Ld_).sum()))
ss = np.linspace(.4, 2.5, 60); a1 = []; a2 = []; a3 = []; a4 = []
for s in ss:
    P_ = pmf(s); a1.append((P_*Ld_).sum()); a2.append(ent(P_)); a3.append((P_*huff(P_)).sum())
    a4.append((P_*np.ceil(-np.log2(Pd))).sum())
for s in (0.5, 1., 1.5, 2.):
    P_ = pmf(s); print('sigma', s, 'H %.3f own %.3f mism %.3f shannon-mism %.3f D %.3f' % (ent(P_), (P_*huff(P_)).sum(), (P_*Ld_).sum(), (P_*np.ceil(-np.log2(Pd))).sum(), (P_*np.log2(P_/Pd)).sum()))
fig, ax = plt.subplots(figsize=(5.2, 3.3))
ax.plot(ss, a2, 'k-', label='entropy $H(P)$'); ax.plot(ss, a3, 'r--', label='Huffman for the true $P$'); ax.plot(ss, a1, 'b-.', label=r'Huffman designed for $\sigma=1$')
ax.set_xlabel(r'true standard deviation $\sigma/\sigma_{\rm design}$'); ax.set_ylabel('mean length (bit per sample)'); ax.legend(); fig.tight_layout(); fs.save(fig, 'ch21_more4_mismatch')
