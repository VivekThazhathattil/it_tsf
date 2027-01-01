import numpy as np, sys, os, time, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
from scipy.stats import norm
t0 = time.time()
h2 = lambda x: np.where((x > 0) & (x < 1), -x*np.log2(np.clip(x, 1e-300, 1))-(1-x)*np.log2(np.clip(1-x, 1e-300, 1)), 0.)
# ---------- A three-source SW
p = 0.1; pm = {}
for x1, x2, z in itertools.product((0, 1), repeat=3):
    x3 = x1 ^ x2 ^ z; pm[(x1, x2, x3)] = pm.get((x1, x2, x3), 0)+0.25*(p if z else 1-p)
def H(idx):
    d = {}
    for k, v in pm.items(): kk = tuple(k[i] for i in idx); d[kk] = d.get(kk, 0)+v
    return -sum(v*np.log2(v) for v in d.values() if v > 0)
Hj = H((0, 1, 2)); print('A H(X1X2X3)=%.4f h(0.1)=%.4f' % (Hj, h2(0.1)))
for S in [(0,), (1,), (2,), (0, 1), (0, 2), (1, 2)]:
    Sc = tuple(i for i in range(3) if i not in S); print('A H(X_S|X_Sc) S=%s: %.4f ; H(X_S)=%.4f' % (S, Hj-H(Sc), H(S)))
for a, b in [(0, 1), (0, 2), (1, 2)]: print('A I(X%d;X%d)=%.5f' % (a+1, b+1, H((a,))+H((b,))-H((a, b))))
rs = [Hj-H((1, 2)), Hj-H((0, 2)), Hj-H((0, 1))]
sym = Hj/3; print('A symmetric point', sym, 'pair sum', 2*sym, 'vs', Hj-H((2,)))
def poly(R3):
    lo = Hj-H((1, 2)); lo2 = Hj-H((0, 2)); s = Hj-R3  # R1>=H(X1|X2X3), R2>=H(X2|X1X3), R1+R2>=H(X1X2|X3)=Hj-H(X3), R1>=? also R1+R2+R3>=Hj
    return lo, lo2, max(Hj-H((2,)), Hj-R3)
fig, ax = plt.subplots(figsize=(5.2, 3.4))
for R3, c, ls in ((Hj-H((0, 1)), 'k', '-'), (sym, 'r', '--'), (1.0, 'b', '-.')):
    lo1, lo2, sm = poly(R3); top = 2.2
    ax.fill([lo1, top, top, lo1, lo1], [top, top, lo2, sm-lo1, top][::1] if False else [sm-lo1 if sm-lo1 > lo2 else lo2, lo2 if False else lo2, top, top, sm-lo1] , color='none')
    v = [(lo1, top), (lo1, max(lo2, sm-lo1)), (max(lo1, sm-lo2), lo2), (top, lo2), (top, top)]
    ax.plot([a for a, b in v], [b for a, b in v], color=c, ls=ls, label=r'$R_3=%.3f$' % R3)
ax.set_xlim(0.3, 1.6); ax.set_ylim(0.3, 1.6); ax.set_xlabel(r'$R_1$ (bit per symbol)'); ax.set_ylabel(r'$R_2$ (bit per symbol)'); ax.legend(fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch17_more6_sw3', params=dict(p=p))
# ---------- B varying correlation
def req(p, n, eps=1e-3): 
    V = p*(1-p)*np.log2((1-p)/p)**2; return float(h2(p)+np.sqrt(V/n)*norm.isf(eps))
for pp in (0.03, 0.25): print('B p=%.2f h=%.4f  req n=500: %.4f  n=2000: %.4f' % (pp, h2(pp), req(pp, 500), req(pp, 2000)))
q = np.linspace(0, 1, 101); ps = (0.03, 0.25)
avg_ad = (1-q)*req(ps[0], 500)+q*req(ps[1], 500); wc = req(ps[1], 500)+0*q; avg_asym = (1-q)*h2(ps[0])+q*h2(ps[1])
for qq in (0.1, 0.2, 0.5): i = int(qq*100); print('B q=%.1f: adaptive avg %.4f fixed worst-case %.4f asymptotic avg %.4f ; fixed rate %.4f has outage %.2f' % (qq, avg_ad[i], wc[i], avg_asym[i], req(ps[0], 500), qq))
fig, ax = plt.subplots(figsize=(5.2, 3.4)); ax.plot(q, wc, 'k-', label=r'fixed rate, no outage ($p_{\max}$)'); ax.plot(q, avg_ad, 'r--', label=r'adaptive rate, finite $n=500$'); ax.plot(q, avg_asym, 'b-.', label=r'adaptive, $n\to\infty$ (average $h(p)$)'); ax.plot(q, 0*q+req(ps[0], 500), 'g:', label='fixed rate for the calm state only')
ax.set_xlabel(r'fraction $q$ of blocks in the bursty state ($p=0.25$)'); ax.set_ylabel(r'rate $R$ (bit per source bit)'); ax.set_ylim(0.15, 1.4); ax.legend(fontsize=7, loc='upper left', bbox_to_anchor=(0.0, 0.98), ncol=1)
fig.tight_layout(); fs.save(fig, 'ch17_more6_vary', params=dict(ps=ps, n=500))
# ---------- C converse chain with an actual random binning (n=12)
n = 12; Nn = 1<<n; pc = 0.1; rng = np.random.default_rng(1)
xs = np.arange(Nn); pop = np.array([bin(i).count('1') for i in range(Nn)])
dist = pop[xs[:, None] ^ xs[None, :]]  # dist[x,y]
Pxy = 2.0**-n*pc**dist*(1-pc)**(n-dist); Hxy = -np.sum(Pxy*np.log2(Pxy))
HXgY = n*h2(pc); print('C n=%d H(X|Y)=%.4f  H(X,Y)=%.4f' % (n, HXgY, Hxy))
rows = []
for m in (6, 7, 8, 9, 10):
    b = rng.integers(0, 1<<m, Nn); Pmy = np.zeros((1<<m, Nn)); np.add.at(Pmy, b, Pxy)
    Hmy = -np.sum(Pmy[Pmy > 0]*np.log2(Pmy[Pmy > 0])); HXgMY = Hxy-Hmy
    best = np.full((1<<m, Nn), np.inf); arg = np.zeros((1<<m, Nn), int)
    for x in range(Nn):
        d = dist[x]; upd = d < best[b[x]]; idx = np.where(upd)[0]; best[b[x], idx] = d[idx]; arg[b[x], idx] = x
    ok = arg[b[xs][:, None], xs[None, :]] == xs[:, None]; Pe = 1-np.sum(Pxy*ok)
    Pm = np.zeros(1<<m); np.add.at(Pm, b, Pxy.sum(1)); HM = -np.sum(Pm[Pm > 0]*np.log2(Pm[Pm > 0])); Py = Pxy.sum(0); HMgY = Hmy-(-np.sum(Py*np.log2(Py)))
    fano = h2(Pe)+Pe*n
    rows.append((m, HM, HMgY, HXgY-HXgMY, HXgMY, fano, Pe)); print('C m=%d (R=%.3f): H(M)=%.3f H(M|Y)=%.3f I(X;M|Y)=H(X|Y)-H(X|MY)=%.3f [H(X|MY)=%.3f <= Fano %.3f]  Pe=%.4f ; Fano rate bound R>= %.3f' % (m, m/n, HM, HMgY, HXgY-HXgMY, HXgMY, fano, Pe, (HXgY-fano)/n), flush=True)
for nn in (100, 1000, 10000): print('C n=%d eps=1e-3: Fano converse R >= %.4f ; normal approx needs %.4f ; entropy %.4f' % (nn, HXgY/n-(1/nn+1e-3), req(0.1, nn), h2(0.1)))
# ---------- D Korner-Marton
def binning_err(n, m, Hm, w, order, p):
    cols = [int(sum(int(Hm[i, j]) << i for i in range(m))) for j in range(n)]
    syn = np.zeros(1, dtype=np.int64)
    for c in cols: syn = np.concatenate([syn, syn ^ c])
    _, first = np.unique(syn[order], return_index=True); lead = order[first]
    return 1-np.sum(p**w[lead]*(1-p)**(n-w[lead]))
pk = 0.05; resd = {}
for nn, nH in ((12, 20), (16, 12), (20, 4)):
    w = np.zeros(1, dtype=np.int64)
    for j in range(nn): w = np.concatenate([w, w+1])
    order = np.argsort(w, kind='stable'); ms = list(range(2, nn, 1)) if nn < 20 else list(range(4, 14))
    resd[nn] = (np.array(ms)/nn, [np.mean([binning_err(nn, m, rng.integers(0, 2, (m, nn)), w, order, pk) for _ in range(nH)]) for m in ms])
    print('D n=%d' % nn, [(round(a, 3), float('%.3g' % b)) for a, b in zip(*resd[nn])], flush=True)
print('D h(0.05)=%.4f ; KM sum rate 2h=%.4f ; SW sum rate H(X,Y)=1+h=%.4f ; naive 2' % (h2(pk), 2*h2(pk), 1+h2(pk)))
fig, ax = plt.subplots(figsize=(5.2, 3.4))
for (nn, (r, e)), c, ls in zip(resd.items(), 'rbk', ['--', '-.', '-']): ax.semilogy(r, np.maximum(e, 1e-4), color=c, ls=ls, marker='o', ms=3, label=r'$n=%d$' % nn)
ax.axvline(float(h2(pk)), color='g', ls=':', label=r'$h(0.05)=0.286$'); ax.set_xlabel(r'rate of each encoder $m/n$ (bit per source bit)'); ax.set_ylabel(r'error probability for $Z=X\oplus Y$'); ax.legend(fontsize=8); ax.set_ylim(1e-4, 1.5)
fig.tight_layout(); fs.save(fig, 'ch17_more6_km', params=dict(p=pk))
# ---------- E binning mod 5
xr = np.arange(16); bad4 = 0; ok5 = True
for x in xr:
    for y in range(max(0, x-2), min(15, x+2)+1):
        cand = [v for v in range(max(0, y-2), min(15, y+2)+1) if v % 5 == x % 5]; ok5 &= (cand == [x])
        cand4 = [v for v in range(max(0, y-2), min(15, y+2)+1) if v % 4 == x % 4]; bad4 += (len(cand4) > 1)
print('E mod 5 decodes all pairs:', ok5, ' ; mod 4 ambiguous pairs:', bad4, ' rate log2 5=%.3f vs 4 bits' % np.log2(5))
fig, ax = plt.subplots(figsize=(5.2, 2.6)); cols = ['k', 'r', 'b', 'c', 'm']
for x in xr: ax.plot([x], [0], 'o', color=cols[x % 5], ms=9)
ax.plot([6], [0], 'o', mfc='none', mec='k', ms=15)
ax.annotate('', xy=(8.2, 0.35), xytext=(3.8, 0.35), arrowprops=dict(arrowstyle='<->')); ax.text(6, 0.45, r'$|x-y|\leq 2$ around $y=6$', ha='center', fontsize=8)
ax.set_xlim(-0.8, 15.8); ax.set_ylim(-0.4, 0.8); ax.set_yticks([]); ax.set_xticks(xr); ax.set_xlabel(r'$x$ (colour $=x\ \mathrm{mod}\ 5$ = the bin index sent)'); 
fig.tight_layout(); fs.save(fig, 'ch17_more6_bins', params={})
# ---------- F WZ vs SW + scalar quantiser (Gaussian)
rho = 0.9; s2c = 1-rho**2; rng = np.random.default_rng(5); Ns = 20000
y = rng.standard_normal(Ns); xg = rho*y+np.sqrt(s2c)*rng.standard_normal(Ns)
Ds = []; Rsw = []; 
for dl in (0.2, 0.3, 0.4, 0.5, 0.7, 1.0, 1.4):
    # H(Q|Y): Q=floor(X/dl), X|Y~N(rho y, s2c)
    qs = np.arange(-int(8/dl), int(8/dl)+1); yy = y[:4000]; mu = rho*yy; sd = np.sqrt(s2c)
    edges = (qs[None, :]*dl-mu[:, None])/sd; pq = norm.cdf(edges+dl/sd)-norm.cdf(edges); Hq = -np.mean(np.sum(np.where(pq > 1e-15, pq*np.log2(np.clip(pq, 1e-300, 1)), 0), 1))
    # distortion with decoder using y: x_hat = E[X|Q,Y]
    ql = np.floor(xg/dl).astype(int); a = (ql*dl-rho*y)/sd; b = (ql*dl+dl-rho*y)/sd; xh = rho*y+sd*(norm.pdf(a)-norm.pdf(b))/np.clip(norm.cdf(b)-norm.cdf(a), 1e-300, 1)
    D = np.mean((xg-xh)**2); Ds.append(D); Rsw.append(Hq)
    print('F step %.2f: SW rate H(Q|Y)=%.4f D=%.5f ; WZ bound 0.5log2(%.2f/D)=%.4f ; gap %.4f ; no-side-info 0.5log2(1/D)=%.4f' % (dl, Hq, D, s2c, 0.5*np.log2(s2c/D), Hq-0.5*np.log2(s2c/D), 0.5*np.log2(1/D)))
print('F high-resolution gap 0.5log2(2 pi e/12) = %.4f bit' % (0.5*np.log2(2*np.pi*np.e/12)))
Dg = np.logspace(-3, np.log10(0.19), 100)
fig, ax = plt.subplots(figsize=(5.2, 3.4)); ax.semilogx(Dg, 0.5*np.log2(s2c/Dg), 'k-', label='Wyner--Ziv bound'); ax.semilogx(Dg, 0.5*np.log2(1/Dg), 'b-.', label='no side information'); ax.semilogx(Ds, Rsw, 'r--o', ms=3, label='scalar quantiser + Slepian--Wolf')
ax.set_xlabel(r'distortion $D$ (mean squared error)'); ax.set_ylabel('rate (bit per sample)'); ax.legend(fontsize=8); ax.set_ylim(0, 4)
fig.tight_layout(); fs.save(fig, 'ch17_more6_wzsw', params=dict(rho=rho))
print('total', time.time()-t0)
