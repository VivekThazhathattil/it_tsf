import numpy as np, sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
from scipy.special import erf
h2 = lambda x: np.where((x > 0) & (x < 1), -x*np.log2(np.clip(x, 1e-300, 1)) - (1-x)*np.log2(np.clip(1-x, 1e-300, 1)), 0.)
t0 = time.time(); rng = np.random.default_rng(5)
# ---- A: random binning simulation (exact average error over random linear binning matrices)
p = 0.1
def binning_err(n, m, H, w, order):
    cols = [int(sum(int(H[i, j]) << i for i in range(m))) for j in range(n)]
    syn = np.zeros(1, dtype=np.int64)
    for c in cols: syn = np.concatenate([syn, syn ^ c])
    _, first = np.unique(syn[order], return_index=True)
    lead = order[first]
    return 1 - np.sum(p**w[lead]*(1-p)**(n-w[lead]))
res = {}
for n, nH in ((12, 20), (16, 12), (20, 4)):
    w = np.zeros(1, dtype=np.int64)
    for j in range(n): w = np.concatenate([w, w+1])
    order = np.argsort(w, kind='stable')
    ms = list(range(2, n+1, 1)) if n < 20 else list(range(6, 18))
    res[n] = (np.array(ms)/n, [np.mean([binning_err(n, m, rng.integers(0, 2, (m, n)), w, order) for _ in range(nH)]) for m in ms])
print('A time', time.time()-t0)
fig, ax = plt.subplots()
for (n, (r, e)), c, ls in zip(res.items(), 'rbk', ['--', '-.', '-']): ax.semilogy(r, np.maximum(e, 1e-3), color=c, ls=ls, marker='o', ms=3, label=r'$n=%d$' % n)
ax.axvline(float(h2(0.1)), color='g', ls=':', label=r'$H(Z)=h(0.1)=0.469$'); ax.set_xlabel(r'rate $R=m/n$ (bit per source bit)'); ax.set_ylabel('block error probability'); ax.legend(fontsize=8); ax.set_ylim(1e-3, 1.5)
fs.save(fig, 'ch17_more5_binning', params=dict(p=p))
for n in res:
    r, e = res[n]; print('A n', n, [(round(a, 3), float('%.3g' % b)) for a, b in zip(r, e)])
# ---- B: nested scalar Wyner-Ziv quantiser
rho = 0.9; s2c = 1-rho**2; sw = np.sqrt(1/rho**2-1); N = 400000
x = rng.standard_normal(N); y = x+sw*rng.standard_normal(N)
def wz_dist(M, d):
    q = np.round(x/d).astype(int); r = np.mod(q, M)
    yh = rho**2*y; k0 = np.round((yh/d - r)/M).astype(int); kq = k0*M+r  # candidate in coset nearest to y estimate
    c = kq*d; v = d*d/12
    xh = (c/v + yh/s2c)/(1/v+1/s2c)
    return np.mean((x-xh)**2)
Ms = [2, 3, 4, 6, 8, 12, 16]; Rs = np.log2(Ms); Dm = []
for M in Ms:
    ds = np.linspace(0.1, 3, 60)/np.sqrt(M)**0.0; Dm.append(min(wz_dist(M, d) for d in np.linspace(0.05, 1.5, 60)))
Dm = np.array(Dm)
print('B', [(M, round(float(d), 4), round(float(s2c*2**(-2*R)), 4), round(10*np.log10(d/(s2c*2**(-2*R))), 2)) for M, R, d in zip(Ms, Rs, Dm)])

nodes0, wts0 = np.polynomial.hermite_e.hermegauss(120); wts0 = wts0/wts0.sum()
def cell_entropy(d):
    ed = (np.arange(-int(9/d)-1, int(9/d)+2)+0.5)*d; ed = np.concatenate([[-np.inf], ed, [np.inf]]); tot = 0
    for nd, wt in zip(nodes0, wts0):
        pc = np.diff(0.5*(1+erf((ed-rho**2*(nd/rho))/np.sqrt(2*s2c)/np.sqrt(2)*np.sqrt(2)))) ; pc = pc[pc > 0]; tot += wt*(-np.sum(pc*np.log2(pc)))
    return tot
def sw_dist(d):
    q = np.round(x/d); c = q*d; v = d*d/12; yh = rho**2*y
    return np.mean((x-(c/v+yh/s2c)/(1/v+1/s2c))**2)
dd = np.array([0.08, 0.12, 0.2, 0.3, 0.45, 0.7, 1.0]); Rsw = np.array([cell_entropy(d) for d in dd]); Dsw = np.array([sw_dist(d) for d in dd])
print('B ideal SW', [(d, round(float(r), 3), round(float(D_), 5), round(float(s2c*2**(-2*r)), 5), round(float(r-0.5*np.log2(s2c/D_)), 3)) for d, r, D_ in zip(dd, Rsw, Dsw)])
Rg = np.linspace(0.3, 4.1, 100)
fig, ax = plt.subplots()
ax.semilogy(Rg, 2**(-2*Rg), 'b-.', label='no side information, $2^{-2R}$')
ax.semilogy(Rg, s2c*2**(-2*Rg), 'k-', label=r'Wyner--Ziv bound $(1-\rho^2)2^{-2R}$')
ax.semilogy(Rs, Dm, 'ro--', label='scalar quantiser, index mod $M$ (simulated)')
ax.semilogy(Rsw, Dsw, 'gs:', label='scalar quantiser, ideal Slepian--Wolf coding of index')
ax.set_xlabel(r'rate $R=\log_2 M$ (bit per sample)'); ax.set_ylabel('mean-square error $D$'); ax.legend(fontsize=8, loc='lower left')
fs.save(fig, 'ch17_more5_nested', params=dict(rho=rho, N=N))
# ---- C: binary Wyner-Ziv
pp = 0.11; D = np.linspace(1e-6, pp, 2000)
star = D*(1-pp)+(1-D)*pp; g = h2(star)-h2(D)
pts = np.vstack([np.column_stack([D, g]), [[pp, 0.]]])
hull = [0]
# lower convex envelope via monotone chain
P = pts[np.argsort(pts[:, 0])]
st = []
for q in P:
    while len(st) >= 2 and (st[-1][0]-st[-2][0])*(q[1]-st[-2][1]) - (st[-1][1]-st[-2][1])*(q[0]-st[-2][0]) <= 0: st.pop()
    st.append(q)
st = np.array(st); Dg = np.linspace(1e-6, pp, 300); Rwz = np.interp(Dg, st[:, 0], st[:, 1])
Rcond = h2(pp)-h2(Dg); Rx = 1-h2(Dg)
tang = st[st[:, 0] > 0][np.argmax(np.diff(st[:, 0])) if False else 0]
big = np.argmax(np.diff(st[:, 0])); print('C hull segment from D=', st[big, 0], 'to', st[big+1, 0], 'g at start', st[big, 1])
for d in (0.02, 0.04, 0.06, 0.08, 0.10): print('C D', d, 'Rcond', float(h2(pp)-h2(d)), 'Rwz', float(np.interp(d, st[:, 0], st[:, 1])), 'g', float(h2(d*(1-pp)+(1-d)*pp)-h2(d)), 'Rx', float(1-h2(d)))
fig, ax = plt.subplots()
ax.plot(Dg, Rx, 'b-.', label=r'no side information $1-h(D)$'); ax.plot(Dg, Rwz, 'r--', label='Wyner--Ziv (lower convex envelope)')
ax.plot(D, g, 'm:', label=r'$h(D*p)-h(D)$ before convexification'); ax.plot(Dg, Rcond, 'k-', label=r'encoder also sees $Y$: $h(p)-h(D)$')
ax.set_xlabel('Hamming distortion $D$'); ax.set_ylabel('rate (bit per sample)'); ax.legend(fontsize=8, loc='upper right'); ax.set_xlim(0, 0.115); ax.set_ylim(0, 1.0)
fs.save(fig, 'ch17_more5_binwz', params=dict(p=pp))
# ---- D: bit planes
dl = 1/16; edges = (np.arange(257)-128)*dl; edges[0] = -np.inf; edges[-1] = np.inf
cdf = lambda z: 0.5*(1+erf(z/np.sqrt(2)))
def plane_entropies(mu, sd):
    pc = np.diff(cdf((edges-mu)/sd)); pc = pc/pc.sum(); out = np.zeros(8)
    for k in range(8):
        blk = pc.reshape(2**(k+1), -1); pre = blk.sum(1).reshape(2**k, 2); den = pre.sum(1); pr = np.where(den > 0, pre[:, 1]/np.maximum(den, 1e-300), 0)
        out[k] = np.sum(den*h2(pr))
    return out
nodes, wts = np.polynomial.hermite_e.hermegauss(120); wts = wts/wts.sum()
sdY = 1/rho; H0 = plane_entropies(0, 1)
Hc = sum(wt*plane_entropies(rho**2*sdY*nd, np.sqrt(s2c)) for nd, wt in zip(nodes, wts))
print('D planes no SI', H0.round(3), H0.sum(), ' with SI', Hc.round(3), Hc.sum(), ' h(X|Y)-log dl', 0.5*np.log2(2*np.pi*np.e*s2c)+4, 'h(X)-log dl', 0.5*np.log2(2*np.pi*np.e)+4)
fig, ax = plt.subplots(); k = np.arange(1, 9); wd = 0.38
ax.bar(k-wd/2, H0, wd, color='w', edgecolor='b', hatch='//', label='encoder alone, $H(B_k|B_1..B_{k-1})$')
ax.bar(k+wd/2, Hc, wd, color='w', edgecolor='r', hatch='\\\\', label='decoder knows $Y$, $H(B_k|B_1..B_{k-1},Y)$')
ax.set_xlabel('bit plane $k$ (1 = most significant)'); ax.set_ylabel('entropy (bit)'); ax.legend(fontsize=8, loc='upper left'); ax.set_ylim(0, 1.7)
fs.save(fig, 'ch17_more5_planes', params=dict(rho=rho, delta=dl))
print('total', time.time()-t0)
