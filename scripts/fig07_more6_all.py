import numpy as np, figstyle as fs
from scipy.stats import norm
from scipy.special import erfc, ndtri
from scipy import integrate
plt = fs.plt
def lloyd(N, pdf, x, it=400):
    dx = x[1]-x[0]; t = np.linspace(x[0], x[-1], N+2)[1:-1]; t = np.linspace(-2, 2, N+1)[1:-1] if N > 1 else np.array([])
    cb = np.linspace(-2, 2, N)
    for _ in range(it):
        t = 0.5*(cb[1:]+cb[:-1]); idx = np.searchsorted(t, x); w = pdf*dx
        num = np.bincount(idx, w*x, N); den = np.bincount(idx, w, N); cb = np.where(den > 0, num/np.maximum(den, 1e-300), cb)
    idx = np.searchsorted(0.5*(cb[1:]+cb[:-1]), x); return np.sum(pdf*(x-cb[idx])**2)*dx, np.bincount(idx, pdf*dx, N)
x = np.linspace(-9, 9, 36001); pdf = norm.pdf(x)
# ---- A: Bennett
print('Bennett const pi*sqrt3/2 =', np.pi*np.sqrt(3)/2, ' ECSQ const 2*pi*e/12 =', 2*np.pi*np.e/12)
Ns = [2, 4, 8, 16, 32, 64]; Dl = []
for N in Ns:
    D, pr = lloyd(N, pdf, x); Dl.append(D); R = np.log2(N); print('N', N, 'D_LM', round(D, 5), 'D*4^R', round(D*4**R, 4), 'Bennett', round(np.pi*np.sqrt(3)/2/4**R, 5), 'H of cells', round(-np.sum(pr[pr > 0]*np.log2(pr[pr > 0])), 3))
Rl = np.log2(Ns); Dl = np.array(Dl)
dl = np.logspace(-1.3, 0.3, 25); He = []; De = []
for d in dl:
    edges = np.arange(-12, 12+d, d); cdf = norm.cdf(edges); pr = np.diff(cdf); mids = edges[:-1]
    cen = np.where(pr > 1e-300, (norm.pdf(edges[:-1])-norm.pdf(edges[1:]))/np.maximum(pr, 1e-300), 0)  # centroid
    He.append(-np.sum(pr[pr > 0]*np.log2(pr[pr > 0]))); De.append(1-np.sum(pr*cen**2))
He = np.array(He); De = np.array(De); k = np.argmin(abs(He-3)); print('ECSQ at H~3:', He[k], De[k], De[k]*4**He[k], 'RD D=', 4**-He[k])
fig, ax = plt.subplots(); ax.plot(Rl, 10*np.log10(Dl*4**Rl), 'ro-', label='Lloyd--Max, $R=\\log_2N$'); ax.axhline(10*np.log10(np.pi*np.sqrt(3)/2), color='r', ls=':', label='Bennett limit $\\pi\\sqrt{3}/2$')
m = He > 1; ax.plot(He[m], 10*np.log10(De[m]*4**He[m]), 'b--', label='uniform + entropy coding, $R=H$'); ax.axhline(10*np.log10(2*np.pi*np.e/12), color='b', ls=':', label='$2\\pi\\mathrm{e}/12$')
ax.axhline(0, color='k', label='rate--distortion bound'); ax.set_xlabel('rate $R$ (bit/sample)'); ax.set_ylabel('$10\\log_{10}(D\\,4^R/\\sigma^2)$ (dB)'); ax.set_xlim(0.8, 6.2); ax.set_ylim(-0.5, 8.5); ax.legend(fontsize=7, loc='upper center', ncol=2); fig.tight_layout(); fs.save(fig, 'ch07_more6_bennett')
# ---- B: lattices
rng = np.random.default_rng(5)
def decDn(v):
    f = np.round(v); par = f.sum() % 2
    if par == 0: return f
    r = v-f; i = np.argmax(np.abs(r)); f[i] += 1 if r[i] > 0 else -1; return f
def decDnB(V):
    F = np.round(V); bad = (F.sum(1) % 2) != 0; R = V-F; i = np.argmax(np.abs(R), 1); s = np.where(R[np.arange(len(V)), i] > 0, 1, -1)
    F[bad, i[bad]] += s[bad]; return F
def Gmc(name, n, N=400000):
    V = rng.uniform(0, 20, (N, n))
    if name == 'Z': Q = np.round(V); vol = 1
    elif name == 'D4': Q = decDnB(V); vol = 2
    elif name == 'E8':
        a = decDnB(V); b = decDnB(V-0.5)+0.5; Q = np.where((((V-a)**2).sum(1) < ((V-b)**2).sum(1))[:, None], a, b); vol = 1
    elif name == 'A2':
        B = np.array([[1, 0], [0.5, np.sqrt(3)/2]]); c = V@np.linalg.inv(B); best = None; cand = []
        for di in (-1, 0, 1):
            for dj in (-1, 0, 1):
                cc = np.floor(c)+[di, dj]; p = cc@B; cand.append((((V-p)**2).sum(1), p))
        e = np.stack([q[0] for q in cand]); j = e.argmin(0); Q = np.stack([q[1] for q in cand])[j, np.arange(N)]; vol = np.sqrt(3)/2
    return np.mean(((V-Q)**2).sum(1))/n/vol**(2/n)
Gs = {}
for nm, n in (('Z', 1), ('A2', 2), ('D4', 4), ('E8', 8)): Gs[nm] = Gmc(nm, n); print(nm, 'G MC', round(Gs[nm], 5), 'gain over Z (dB)', round(10*np.log10((1/12)/Gs[nm]), 3))
print('A2 exact 5/(36 sqrt3)', 5/(36*np.sqrt(3)), 'sphere limit', 1/(2*np.pi*np.e), 'limit gain dB', 10*np.log10(2*np.pi*np.e/12))
print('bit saved per sample at 1.53 dB', 0.5*np.log2(2*np.pi*np.e/12))
fig, ax = plt.subplots(); ns = [1, 2, 4, 8]; g = [10*np.log10((1/12)/Gs[k]) for k in ('Z', 'A2', 'D4', 'E8')]
ax.plot(ns, g, 'ro-', label='Monte Carlo'); ax.axhline(10*np.log10(2*np.pi*np.e/12), color='k', ls='--', label='limit $n\\to\\infty$: 1.53 dB'); ax.set_xscale('log', base=2); ax.set_xticks(ns); ax.set_xticklabels(['1 ($Z$)', '2 ($A_2$)', '4 ($D_4$)', '8 ($E_8$)'])
ax.set_xlabel('dimension $n$ of the lattice quantiser'); ax.set_ylabel('granular gain over scalar (dB)'); ax.legend(loc='center right'); fig.tight_layout(); fs.save(fig, 'ch07_more6_lattice')
# ---- C: Blahut-Arimoto for Laplace
xs = np.linspace(-9, 9, 241); dxs = xs[1]-xs[0]
lap = np.exp(-np.sqrt(2)*np.abs(xs))/np.sqrt(2); px = lap*dxs; px /= px.sum(); gau = norm.pdf(xs); pg = gau*dxs; pg /= pg.sum()
dist = (xs[:, None]-xs[None])**2
def BA(px, s, it=600):
    q = px.copy()
    for _ in range(it):
        w = q[None]*np.exp(-s*dist); Wc = w/w.sum(1, keepdims=True); q = px@Wc
    D = np.sum(px[:, None]*Wc*dist); R = np.sum(px[:, None]*Wc*np.log2(np.clip(Wc, 1e-300, None)/np.clip(q[None], 1e-300, None))); return D, R
hL = 1+np.log2(2/np.sqrt(2)*np.e/2*2)  # placeholder replaced below
hL = np.log2(2*np.e/np.sqrt(2)*1.0)   # h of Laplace scale b=1/sqrt2: log2(2 e b)
print('h(Laplace unit var)', hL, 'check', 1+np.log2(1/np.sqrt(2))+np.log2(np.e))
ss = [1.5, 2.5, 4, 6, 9, 14, 25]; out = []
for s in ss:
    D, R = BA(px, s); Dg, Rg = BA(pg, s); out.append((D, R, Dg, Rg)); print('s', s, 'Laplace D', round(D, 4), 'R', round(R, 4), 'SLB', round(hL-0.5*np.log2(2*np.pi*np.e*D), 4), 'Gauss-bound', round(0.5*np.log2(1/D), 4), '| Gaussian D', round(Dg, 4), 'R', round(Rg, 4), 'formula', round(0.5*np.log2(1/Dg), 4))
out = np.array(out); Dg_ = np.linspace(0.02, 0.95, 100)
fig, ax = plt.subplots(); ax.plot(Dg_, 0.5*np.log2(1/Dg_), 'k-', label='Gaussian $R(D)$ (upper bound)'); ax.plot(out[:, 0], out[:, 1], 'ro', label='Laplacian, Blahut--Arimoto')
ax.plot(Dg_, np.maximum(hL-0.5*np.log2(2*np.pi*np.e*Dg_), 0), 'b--', label='Shannon lower bound'); ax.plot(out[:, 2], out[:, 3], 'g+', ms=8, label='Gaussian source, BA (check)')
ax.set_xlabel('mean-square distortion $D/\\sigma^2$'); ax.set_ylabel('rate (bit/sample)'); ax.set_ylim(0, 3); ax.legend(fontsize=8); fig.tight_layout(); fs.save(fig, 'ch07_more6_ba')
# ---- D: hard vs soft BPSK
Qf = lambda t: 0.5*erfc(t/np.sqrt(2))
def Csoft(snr):
    s = np.sqrt(snr); f = lambda y: 0.5*(norm.pdf(y, s)+norm.pdf(y, -s))
    I = integrate.quad(lambda y: -f(y)*np.log2(f(y)) if f(y) > 1e-300 else 0, -s-12, s+12, limit=300)[0]
    return I-0.5*np.log2(2*np.pi*np.e)
hb = lambda p: -p*np.log2(p)-(1-p)*np.log2(1-p)
Chard = lambda snr: 1-hb(Qf(np.sqrt(snr)))
from scipy.optimize import brentq
for R in (0.5, 0.25, 0.8):
    ss_ = brentq(lambda s_: Csoft(s_)-R, 1e-3, 30); sh = brentq(lambda s_: Chard(s_)-R, 1e-3, 60)
    print('R', R, 'soft Eb/N0 dB', 10*np.log10(ss_/(2*R)), 'hard Eb/N0 dB', 10*np.log10(sh/(2*R)), 'loss dB', 10*np.log10(sh/ss_))
sg = np.logspace(-2, 1.3, 50); fig, ax = plt.subplots(); ax.semilogx(10*np.log10(sg), [Csoft(v) for v in sg], 'k-', label='soft decisions (BPSK)'); ax.semilogx(10*np.log10(sg), [Chard(v) for v in sg], 'r--', label='hard decisions (BSC)')
ax.semilogx(10*np.log10(sg), 0.5*np.log2(1+sg), 'b:', label='Gaussian input'); ax.set_xscale('linear'); ax.set_xlabel('$E_s/N_0=P/\\sigma^2$ (dB)'); ax.set_ylabel('capacity (bit/use)'); ax.set_ylim(0, 1.3); ax.legend(); fig.tight_layout(); fs.save(fig, 'ch07_more6_hardsoft')
# ---- IV1: gap to capacity
for Pe in (1e-5, 1e-6, 1e-7):
    qi = -ndtri(Pe/2); print('Pe', Pe, 'asymptotic gap dB', 10*np.log10(qi**2/3))
    for Rb in (1, 2, 4, 6):
        M = 2**Rb; req = (M*M-1)/3*(-ndtri(Pe*M/(2*(M-1))))**2; print('  R', Rb, 'SNR req dB', round(10*np.log10(req), 2), 'Shannon dB', round(10*np.log10(2**(2*Rb)-1), 2), 'gap dB', round(10*np.log10(req/(2**(2*Rb)-1)), 2))
print('shaping limit dB', 10*np.log10(np.pi*np.e/6))
fig, ax = plt.subplots(); Rr = np.linspace(0.5, 7, 14); 
for Pe, st in ((1e-5, 'k-o'), (1e-7, 'r--s')):
    gp = []
    for Rb in Rr:
        M = 2**Rb; req = (M*M-1)/3*(-ndtri(Pe*M/(2*(M-1))))**2; gp.append(10*np.log10(req/(M*M-1)))
    ax.plot(Rr, gp, st, label=f'uniform PAM, $P_e={Pe:.0e}$')
ax.axhline(10*np.log10(np.pi*np.e/6), color='b', ls=':', label='shaping gain limit 1.53 dB'); ax.set_xlabel('rate $R$ (bit per real use)'); ax.set_ylabel('gap to capacity $\\Gamma$ (dB)'); ax.legend(fontsize=8); fig.tight_layout(); fs.save(fig, 'ch07_more6_gap')
# ---- IV2: uncoded vs digital
rng = np.random.default_rng(7); S = rng.standard_normal(400000); snrdB = np.arange(-5, 31, 1.0); Du = []; Dm = []
for sd in snrdB:
    sn = 10**(sd/10); y = np.sqrt(sn)*S+rng.standard_normal(S.size); sh = np.sqrt(sn)/(1+sn)*y; Du.append(np.mean((S-sh)**2))
Dq = {1: lloyd(2, pdf, x)[0], 2: lloyd(4, pdf, x)[0], 3: lloyd(8, pdf, x)[0]}; print('Dq', Dq)
print('uncoded sim at 10 dB', Du[15], 'theory', 1/11, ' at 20 dB', Du[25], 1/101)
fig, ax = plt.subplots(); ax.plot(snrdB, 10*np.log10(Du), 'ko', ms=3, label='uncoded, simulated'); ax.plot(snrdB, -10*np.log10(1+10**(snrdB/10)), 'k-', lw=0.7, label='$D=1/(1+\\mathrm{SNR})=2^{-2C}$')
for R, st in ((1, 'r--'), (2, 'b-.'), (3, 'g:')):
    thr = 10*np.log10(4**R-1); Dd = np.where(snrdB >= thr, Dq[R], 1.0); ax.plot(snrdB, 10*np.log10(Dd), st, label=f'digital, {R} bit/sample')
ax.set_xlabel('channel SNR (dB), one source sample per channel use'); ax.set_ylabel('distortion $D/\\sigma^2$ (dB)'); ax.legend(fontsize=8, loc='lower left'); fig.tight_layout(); fs.save(fig, 'ch07_more6_uncoded')
