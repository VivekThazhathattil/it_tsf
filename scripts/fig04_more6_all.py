import numpy as np, figstyle as fs
from scipy import stats, special, optimize, integrate
plt = fs.plt; LS = fs.LS; rng = np.random.default_rng(31)
hb = lambda p: np.where((p <= 0) | (p >= 1), 0.0, -p*np.log2(np.clip(p, 1e-300, 1))-(1-p)*np.log2(np.clip(1-p, 1e-300, 1)))
# ---- N1 BSEC
def Cbsec(e, d): return (1-e)*(1-hb(d/(1-e)))
e0, d0 = 0.1, 0.05; print('BSEC C', Cbsec(e0, d0), 'delta prime', d0/(1-e0), 'h', hb(d0/(1-e0)), 'BSC(delta+eps/2) C', 1-hb(d0+e0/2), 'BSC(delta+eps) C', 1-hb(d0+e0))
W = np.array([[1-e0-d0, e0, d0], [d0, e0, 1-e0-d0]])
def mi(p, W): q = p@W; return sum(p[i]*np.sum(W[i][W[i] > 0]*np.log2(W[i][W[i] > 0]/q[W[i] > 0])) for i in range(len(p)))
ps = np.linspace(0.001, 0.999, 999); Ip = [mi(np.array([p, 1-p]), W) for p in ps]; print('max over input prob', max(Ip), 'at', ps[int(np.argmax(Ip))])
q = np.array([.5, .5])@W; print('output law', q, 'D(row||q)', [np.sum(r*np.log2(r/q)) for r in W])
# generic BA to confirm
def ba(W, it=2000):
    p = np.ones(len(W))/len(W)
    for _ in range(it):
        q = p@W; D = np.array([np.sum(r[r > 0]*np.log2(r[r > 0]/q[r > 0])) for r in W]); p = p*2**D; p /= p.sum()
    return p, mi(p, W)
print('BA', ba(W))
# asymmetric variant: errors only 0->... Z-like to show uniform not optimal
W2 = np.array([[1-e0, e0, 0], [d0*2, e0, 1-e0-2*d0]]); print('asym BA', ba(W2), 'uniform', mi(np.array([.5, .5]), W2))
es = [0.0, 0.1, 0.2, 0.3]; ds = np.linspace(0, 0.3, 200); fig, ax = plt.subplots()
for e, c, l in zip(es, 'krbc', LS): m = ds < 1-e; ax.plot(ds[m], Cbsec(e, ds[m]), c, ls=l, label=r'$\varepsilon=%.1f$' % e)
ax.plot(d0, Cbsec(e0, d0), 'ro'); ax.set_xlabel(r'flip probability $\delta$'); ax.set_ylabel('capacity (bit/use)'); ax.legend(); fs.save(fig, 'ch04_more6_bsec')
# ---- N2 decoders
n = 24; M = 256; dl = 0.1; T = 20000
code = rng.integers(0, 2, (M, n)); dm = (code[:, None, :] != code[None]).sum(2); np.fill_diagonal(dm, 99); print('d_min of random code', dm.min(), 'mean nearest', np.mean(dm.min(1)))
res = dict(ml=0, typ_ok=0, typ_none=0, typ_amb=0, typ_wrong=0, bdd_ok=0)
tbd = (dm.min()-1)//2; dtrue = []; dnear = []
for _ in range(T):
    m = rng.integers(M); z = rng.random(n) < dl; y = code[m] ^ z; d = (code != y).sum(1); dtrue.append(d[m]); dd = np.delete(d, m); dnear.append(dd.min())
    if d[m] < dd.min(): res['ml'] += 1
    elif d[m] == dd.min(): res['ml'] += 0.5  # tie broken at random
    lo, hi = n*dl-2.0, n*dl+2.0  # typicality window: distance within +-2 of n*delta
    cand = np.where((d >= 1) & (d <= 4) | ((d >= 0) & (d <= hi)) & (d >= lo))[0] if False else np.where((d >= 0) & (np.abs(d-n*dl) <= 2.0))[0]
    if len(cand) == 0: res['typ_none'] += 1
    elif len(cand) > 1: res['typ_amb'] += 1
    elif cand[0] == m: res['typ_ok'] += 1
    else: res['typ_wrong'] += 1
    if d[m] <= tbd and dd.min() > tbd: res['bdd_ok'] += 1
print({k: v/T for k, v in res.items()}, 'ML error', 1-res['ml']/T, 't', tbd)
dtrue = np.array(dtrue); dnear = np.array(dnear); print('mean true dist', dtrue.mean(), 'mean nearest wrong', dnear.mean(), 'P(true>near)', np.mean(dtrue > dnear), 'P(tie)', np.mean(dtrue == dnear))
fig, ax = plt.subplots(); bins = np.arange(-0.5, 20.5, 1); ax.hist(dtrue, bins=bins, color='0.8', edgecolor='k', label='distance to the sent codeword'); ax.hist(dnear, bins=bins, histtype='step', color='r', ls='--', lw=1.4, label='distance to the nearest wrong codeword')
ax.set_xlim(-1, 12); ax.set_ylim(0, 9000); ax.set_xlabel('Hamming distance from the received word'); ax.set_ylabel('number of trials (of $2\\times10^4$)'); ax.legend(loc='upper right', fontsize=8); fs.save(fig, 'ch04_more6_decoders', params=dict(n=n, M=M, delta=dl))
# ---- N3 LLR
g = lambda L: np.logaddexp(0, -L)/np.log(2)
def C_llr_awgn(s):
    mu, sd = 2/s**2, 2/s
    return 1-integrate.quad(lambda L: stats.norm.pdf(L, mu, sd)*g(L), mu-12*sd, mu+12*sd, limit=400)[0]
def C_direct_awgn(s):
    f = lambda y, x: 0.5*stats.norm.pdf(y, x, s)
    py = lambda y: f(y, 1)+f(y, -1); h = integrate.quad(lambda y: -py(y)*np.log2(py(y)), -1-12*s, 1+12*s, limit=400)[0]; return h-0.5*np.log2(2*np.pi*np.e*s**2)
for s in [0.5, 1.0, 1.5]: print('sigma', s, 'C llr', C_llr_awgn(s), 'C direct', C_direct_awgn(s))
dd_ = 0.11; ell = np.log((1-dd_)/dd_); print('BSC', 1-((1-dd_)*g(ell)+dd_*g(-ell)), 1-hb(dd_)); print('BEC eps .5', 1-(0.5*g(0.0)+0.5*g(60.)))
sh = optimize.brentq(lambda s: C_llr_awgn(s)-0.5, 0.3, 3); print('sigma for C=0.5', sh, 'Eb/N0 dB (R=1/2): ', 10*np.log10(1/(2*0.5*sh**2)), 'SNR 1/s^2 dB', 10*np.log10(1/sh**2))
dh = stats.norm.sf(1/sh); print('hard decision at same sigma: delta', dh, 'C', 1-hb(dh))
shb = 1/stats.norm.isf(0.11); print('hard sigma for C=0.5', shb, 'Eb/N0 dB', 10*np.log10(1/shb**2), 'gap dB', 10*np.log10(sh**2/shb**2)*-1)
# MC consistency
N = 10**6; x = 1; y = x+sh*rng.standard_normal(N); L = 2*y/sh**2; print('MC C', 1-np.mean(g(L)), 'mean L', L.mean(), 'var L', L.var(), '2*mean', 2*L.mean())
Lg = np.linspace(-12, 24, 800); fig, (a1, a2) = plt.subplots(1, 2, figsize=(9, 3.3))
a1.plot(Lg, g(Lg), 'k'); a1.set_xlabel('log-likelihood ratio $L$'); a1.set_ylabel(r'$\log_2(1+\mathrm{e}^{-L})$ (bit)'); a1.set_xlim(-8, 12); a1.set_ylim(0, 8.5)
a1.stem([ell, -ell], [g(ell), g(-ell)], linefmt='r--', markerfmt='ro', basefmt=' ', label='BSC (0.11)'); a1.stem([0.0], [1.0], linefmt='b-.', markerfmt='bs', basefmt=' ', label='BEC erasure (prob. 0.5)'); a1.legend(fontsize=8, loc='upper right')
mu, sd = 2/sh**2, 2/sh; a2.plot(Lg, stats.norm.pdf(Lg, mu, sd), 'k', label='density of $L$ given $X=0$ (BI-AWGN)'); a2.plot(Lg, stats.norm.pdf(Lg, mu, sd)*g(Lg)*4, 'r--', label=r'density$\times\log_2(1+\mathrm{e}^{-L})\times4$'); a2.set_xlabel('log-likelihood ratio $L$'); a2.set_ylabel('density (1/unit $L$)'); a2.set_xlim(-8, 12); a2.legend(fontsize=7, loc='upper right'); plt.tight_layout(); fs.save(fig, 'ch04_more6_llr')
# ---- N4 Bhattacharyya
dl = 0.1; Z = 2*np.sqrt(dl*(1-dl)); ds_ = np.arange(1, 25)
def pe2(d, dl):  # ML (min distance, ties random) two codewords at distance d, BSC dl
    k = np.arange(0, d+1); pm = stats.binom.pmf(k, d, dl); return np.sum(pm[k > d/2])+0.5*np.sum(pm[k == d/2])
ex = np.array([pe2(d, dl) for d in ds_]); print('Z', Z, 'exact d=1..: ', ex[:6], 'bound 0.5 Z^d', 0.5*Z**ds_[:6], 'ratio d=20', ex[19]/(0.5*Z**20), 'rate exponent', -np.log2(Z), 'Chernoff info BSC', -np.log2(Z))
for dl_ in [0.01, 0.05, 0.11, 0.2]: Z_ = 2*np.sqrt(dl_*(1-dl_)); print('delta', dl_, 'Z', Z_, 'R0', 1-np.log2(1+Z_), 'C', 1-hb(dl_))
# random code check: avg pair error at random distance Binomial(n,1/2) 
n_ = 20; kk = np.arange(0, n_+1); Epair = np.sum(stats.binom.pmf(kk, n_, 0.5)*np.array([pe2(k, dl) if k > 0 else 0.5 for k in kk])); print('n=20 avg pair error exact', Epair, 'bound 0.5((1+Z)/2)^n', 0.5*((1+Z)/2)**n_)
fig, (a1, a2) = plt.subplots(1, 2, figsize=(9, 3.3)); a1.semilogy(ds_, ex, 'ko-', ms=3, label='exact two-codeword error'); a1.semilogy(ds_, 0.5*Z**ds_, 'r--', label=r'$\frac{1}{2}Z^d$ bound'); a1.set_xlabel('Hamming distance $d$ between the codewords'); a1.set_ylabel('error probability'); a1.legend(fontsize=8)
dg = np.linspace(0.001, 0.499, 300); Zg = 2*np.sqrt(dg*(1-dg)); a2.plot(dg, 1-hb(dg), 'k', label='capacity $C$'); a2.plot(dg, 1-np.log2(1+Zg), 'r--', label='cutoff rate $R_0$'); a2.set_xlabel(r'flip probability $\delta$'); a2.set_ylabel('rate (bit/use)'); a2.legend(); plt.tight_layout(); fs.save(fig, 'ch04_more6_bhatt')
# ---- I1 coding theorem plain: repetition vs random coding bound
dl = 0.11; C = 1-hb(dl)
def E0(r): return r-(1+r)*np.log2(dl**(1/(1+r))+(1-dl)**(1/(1+r)))
def Er(R): 
    rr = np.linspace(0, 1, 2001); return np.max(E0(rr)-rr*R)
for R in [0.1, 0.3, 0.4, 0.45]: print('R', R, 'Er', Er(R), 'n for Pe<=1e-6 via bound', np.ceil(6*np.log2(10)/Er(R)))
ns = np.arange(1, 121); 
rep = []
for k in range(1, 61, 2): rep.append((k, stats.binom.sf(k//2, k, dl)))
rep = np.array(rep); print('rep n=3,11,31,59', [(int(k), p) for k, p in rep if k in (3, 11, 31, 59)])
fig, ax = plt.subplots(); ax.semilogy(rep[:, 0], rep[:, 1], 'ko-', ms=3, label=r'repetition code (rate $1/n$)')
nn = np.arange(10, 121); 
for R, c, l in [(0.1, 'r', LS[1]), (0.3, 'b', LS[2])]: ax.semilogy(nn, np.minimum(1, 2.0**(-nn*Er(R))), c, ls=l, label='random-coding bound, $R=%.2f$' % R)
ax.set_xlabel('block length $n$'); ax.set_ylabel('block error probability (BSC $0.11$)'); ax.set_ylim(1e-12, 2); ax.legend(fontsize=8); fs.save(fig, 'ch04_more6_threeways')
# ---- I2 counting
n = 100; dl = 0.11; k = 11
print('log2 C(100,11)', np.log2(special.comb(100, 11)), 'n h(0.11)', n*hb(0.11), 'log2 V(100,11)', np.log2(sum(special.comb(100, j) for j in range(0, 12))), 'sphere packing log2 M <=', n-np.log2(sum(special.comb(100, j) for j in range(0, 12))), 'nC', n*(1-hb(0.11)))
print('typical set prob mass of 5 <= k <= 17', stats.binom.cdf(17, 100, .11)-stats.binom.cdf(4, 100, .11))
