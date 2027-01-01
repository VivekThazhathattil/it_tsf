import numpy as np, heapq, zlib, bz2, lzma, figstyle as fs
plt = fs.plt; LS = fs.LS
def hb(p): return -p*np.log2(p)-(1-p)*np.log2(1-p)
def huff_lengths(p):
    h = [(pi, i, [i]) for i, pi in enumerate(p)]; heapq.heapify(h); L = np.zeros(len(p)); c = len(p)
    while len(h) > 1:
        a = heapq.heappop(h); b = heapq.heappop(h)
        for i in a[2]+b[2]: L[i] += 1
        heapq.heappush(h, (a[0]+b[0], c, a[2]+b[2])); c += 1
    return L
# ---- N1 Renyi + Campbell
p = np.array([0.6, 0.2, 0.1, 0.05, 0.03, 0.02])
def Ha(a):
    if a == 1: return -(p*np.log2(p)).sum()
    if a == np.inf: return -np.log2(p.max())
    return np.log2((p**a).sum())/(1-a)
for a in [0, .5, 1, 2, np.inf]: print('Renyi', a, Ha(a))
LH = huff_lengths(p); print('Huffman lengths', LH, 'mean', (p*LH).sum())
ts = np.linspace(0, 6, 61)
def cost(L, t): return np.log2((p*2**(t*L)).sum())/t if t > 0 else (p*L).sum()
cH = [cost(LH, t) for t in ts]; cT = []; bnd = []
for t in ts:
    al = 1/(1+t); q = p**al/(p**al).sum(); L = np.ceil(-np.log2(q)); cT.append(cost(L, t)); bnd.append(Ha(al))
cT = np.array(cT); bnd = np.array(bnd); assert np.all(cT >= bnd-1e-9) and np.all(cT < bnd+1+1e-9)
for i in [0, 10, 20, 40, 60]: print('t', ts[i], 'alpha', 1/(1+ts[i]), 'H_alpha', bnd[i], 'cost tilted', cT[i], 'cost Huffman', cH[i])
fig, (a1, a2) = plt.subplots(1, 2, figsize=(9, 3.3)); al = np.linspace(0.02, 8, 400)
a1.plot(al, [Ha(a) for a in al], 'k'); a1.axhline(Ha(np.inf), color='r', ls='--', label=r'$H_\infty=-\log_2p_{\max}$'); a1.axhline(np.log2(6), color='b', ls='-.', label=r'$H_0=\log_26$')
a1.plot(1, Ha(1), 'ko'); a1.set_xlabel(r'order $\alpha$'); a1.set_ylabel(r'$H_\alpha$ (bit)'); a1.legend()
a2.plot(ts, bnd, 'k', label=r'lower bound $H_{1/(1+t)}$'); a2.plot(ts, cT, 'r--', label='code tuned to $t$'); a2.plot(ts, cH, 'b-.', label='Huffman code')
a2.set_xlabel('risk parameter $t$'); a2.set_ylabel('exponential cost (bit)'); a2.legend(); plt.tight_layout(); fs.save(fig, 'ch01_more6_renyi', params=dict(p=list(p)))
# ---- N2 block Huffman on sticky Markov chain
a = 0.1
def blockP(n):
    P = np.full(1, 0.5); 
    seqs = np.zeros((1, 0), int)
    for k in range(n):
        if k == 0: seqs = np.array([[0], [1]]); P = np.array([.5, .5]); continue
        s0 = np.hstack([seqs, np.zeros((len(seqs), 1), int)]); s1 = np.hstack([seqs, np.ones((len(seqs), 1), int)])
        last = seqs[:, -1]
        P0 = P*np.where(last == 0, 1-a, a); P1 = P*np.where(last == 1, 1-a, a)
        seqs = np.vstack([s0, s1]); P = np.concatenate([P0, P1])
    return P
ns = list(range(1, 15)); Lr = []; Hn = []
for n in ns:
    P = blockP(n); L = huff_lengths(P); Lr.append((P*L).sum()/n); Hn.append(-(P*np.log2(P)).sum()/n)
    print('n', n, 'Huffman/n', Lr[-1], 'H(X^n)/n', Hn[-1], 'bound', Hn[-1]+1/n)
print('entropy rate', hb(a))
fig, ax = plt.subplots(); ax.plot(ns, Lr, 'ko-', label='Huffman on true blocks'); ax.plot(ns, Hn, 'r--', label=r'$H(X^n)/n$'); ax.plot(ns, np.array(Hn)+1/np.array(ns), 'b-.', label=r'$H(X^n)/n+1/n$')
ax.axhline(hb(a), color='g', ls=':', label='entropy rate $0.469$'); ax.axhline(1, color='m', ls=(0, (5, 1, 1, 1, 1, 1)), label='design ignoring dependence')
ax.set_xlabel('block length $n$'); ax.set_ylabel('bits per symbol'); ax.legend(); fs.save(fig, 'ch01_more6_blockmarkov', params=dict(a=a))
# ---- N3 Zipf
def zipf(M, s):
    w = np.arange(1, M+1)**(-s); return w/w.sum()
print('Zipf s=1')
Ms = [10**2, 10**3, 10**4, 10**5, 10**6]; Hz = []; Lz = []
for M in Ms:
    q = zipf(M, 1.0); H = -(q*np.log2(q)).sum(); L = huff_lengths(q); Hz.append(H); Lz.append((q*L).sum()); print('M', M, 'H', H, 'Huffman', Lz[-1], 'fixed', np.ceil(np.log2(M)), 'log2M', np.log2(M))
ss = np.linspace(0.6, 2.5, 20); Hs = []
for s in ss: q = zipf(10**4, s); Hs.append(-(q*np.log2(q)).sum())
for s in [1.0, 1.5, 2.0]:
    q = zipf(10**4, s); print('s', s, 'H(M=1e4)', -(q*np.log2(q)).sum(), 'p1', q[0], 'M=1e6 H', -(zipf(10**6, s)*np.log2(zipf(10**6, s))).sum())
fig, (a1, a2) = plt.subplots(1, 2, figsize=(9, 3.3)); a1.semilogx(Ms, np.log2(Ms), 'k', label=r'$\log_2M$ (uniform)'); a1.semilogx(Ms, Lz, 'r--o', label='Huffman'); a1.semilogx(Ms, Hz, 'b-.s', label='entropy $H$')
a1.set_xlabel('vocabulary size $M$'); a1.set_ylabel('bits per word'); a1.legend(); a2.plot(ss, Hs, 'k'); a2.axhline(np.log2(1e4), color='r', ls='--', label=r'$\log_2M=13.29$'); a2.set_xlabel('Zipf exponent $s$'); a2.set_ylabel('entropy $H$ (bit), $M=10^4$'); a2.legend()
plt.tight_layout(); fs.save(fig, 'ch01_more6_zipf')
# ---- N4 AR(1) quantised
rng = np.random.default_rng(3); phi = 0.95; N = 10**6; D = 0.1
w = rng.standard_normal(N); x = np.zeros(N); x[0] = w[0]
for t in range(1, N): x[t] = phi*x[t-1]+np.sqrt(1-phi**2)*w[t]
q = np.round(x/D).astype(int)
def ent(v): _, c = np.unique(v, return_counts=True); pr = c/c.sum(); return -(pr*np.log2(pr)).sum(), c, pr
d = q[1:]-q[:-1]; r = q[1:]-np.round(phi*q[:-1]).astype(int)
res = {}
for nm, v in [('raw', q), ('diff', d), ('resid', r)]:
    H, c, pr = ent(v); L = huff_lengths(pr); res[nm] = (H, (pr*L).sum(), len(zlib.compress(v.astype(np.int16).tobytes(), 9))*8/len(v))
    print(nm, 'H', H, 'Huffman', res[nm][1], 'zlib bits/sample', res[nm][2])
print('theory raw', 0.5*np.log2(2*np.pi*np.e)-np.log2(D), 'diff', 0.5*np.log2(2*np.pi*np.e*2*(1-phi))-np.log2(D), 'resid', 0.5*np.log2(2*np.pi*np.e*(1-phi**2))-np.log2(D))
fig, (a1, a2) = plt.subplots(1, 2, figsize=(9, 3.3)); a1.plot(np.arange(400)*1, q[:400]*D, 'k', label='raw $q_t\\Delta$'); a1.plot(np.arange(1, 400), d[:399]*D, 'r--', label='difference'); a1.set_xlabel('sample index $t$'); a1.set_ylabel('value (units of $\\sigma$)'); a1.legend()
for nm, c_, l in zip(['raw', 'diff', 'resid'], 'krb', LS): 
    v = {'raw': q, 'diff': d, 'resid': r}[nm]; u, cnt = np.unique(v, return_counts=True); a2.semilogy(u, cnt/cnt.sum(), c_, ls=l, label=nm)
a2.set_xlim(-60, 60); a2.set_ylim(1e-5, 1); a2.set_xlabel('integer symbol value'); a2.set_ylabel('relative frequency'); a2.legend(); plt.tight_layout(); fs.save(fig, 'ch01_more6_ar1', params=dict(phi=phi, D=D, N=N))
# ---- I1 compressibility
rng = np.random.default_rng(5); n = 10**6
def tb(arr): b = arr.astype(np.uint8).tobytes(); return b
srcs = {}
srcs['uniform bytes'] = (rng.integers(0, 256, n), 8.0)
pp = 0.9**np.arange(16); pp /= pp.sum(); srcs['skewed iid (16 symbols)'] = (rng.choice(16, n, p=pp), -(pp*np.log2(pp)).sum())
st = np.zeros(n, int)
fl = rng.random(n) < 0.1
st = np.cumsum(fl) % 2; srcs['sticky binary (a=0.1) as bytes'] = (st, hb(0.1))
b0 = zlib.compress(tb(srcs['skewed iid (16 symbols)'][0]), 9); srcs['skewed iid, compressed twice'] = (np.frombuffer(b0, np.uint8), 8.0)
print('compressibility table (bits per input byte; entropy per byte in last column)')
rows = []
for k, (arr, H) in srcs.items():
    b = tb(arr); nb = len(b)
    print(k, 'zlib', len(zlib.compress(b, 9))*8/nb, 'bz2', len(bz2.compress(b, 9))*8/nb, 'lzma', len(lzma.compress(b))*8/nb, 'entropy/byte', H)
print('counting: bits n=20 files, fraction that can be shortened by >=k bits <=', [(k, 2.0**(-k+1)) for k in [1, 2, 8, 16]])
# ---- I2 conditional entropy
PX1 = 0.5*0.5+0.5*0.0; print('PX1', PX1, 'H(X)', hb(PX1), 'H(X|Y=y1)', 1.0, 'H(X|Y=y2)', 0.0, 'H(X|Y)', 0.5)
for y, pxy in [('y1', 0.5), ('y2', 0.0)]:
    pr = np.array([1-pxy, pxy]); pm = np.array([1-PX1, PX1]); kl = sum(pr[i]*np.log2(pr[i]/pm[i]) for i in range(2) if pr[i] > 0); print(y, 'D(P_X|y||P_X)', kl)
print('mean D = I =', 0.5*(0.5*np.log2(.5/.75)+.5*np.log2(.5/.25))+0.5*np.log2(1/.75), 'check', hb(PX1)-0.5)
fig, ax = plt.subplots(); ax.bar([0, 1, 2], [hb(PX1), 1.0, 0.0], color='0.8', edgecolor='k'); ax.axhline(0.5, color='r', ls='--', label=r'$H(X|Y)=0.5$'); ax.set_xticks([0, 1, 2]); ax.set_xticklabels(['$H(X)$', '$H(X|Y=y_1)$', '$H(X|Y=y_2)$'])
ax.set_ylabel('entropy (bit)'); ax.legend(); fs.save(fig, 'ch01_more6_condent')
