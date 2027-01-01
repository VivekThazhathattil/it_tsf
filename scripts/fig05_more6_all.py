import numpy as np, figstyle as fs
from scipy import stats, special, integrate
plt = fs.plt; LS = fs.LS; rng = np.random.default_rng(41)
hb = lambda p: -p*np.log2(p)-(1-p)*np.log2(1-p)
# ---- N1 stuck-at
n = 20; p = 0.1; labels_cache = {}
allw = np.arange(2**n, dtype=np.int64)
def trial(k, labels):
    s = rng.random(n) < p; v = rng.integers(0, 2, n); ns = s.sum()
    mask = 0; val = 0
    for i in range(n):
        if s[i]: mask |= (1 << i); val |= (int(v[i]) << i)
    cons = allw[(allw & mask) == val]; m = rng.integers(0, 2**k)
    return np.any(labels[cons] == m), ns
ks = list(range(8, 20)); suc = []; simp = []
for k in ks:
    labels = rng.integers(0, 2**k, 2**n); r = [trial(k, labels) for _ in range(300)]; suc.append(np.mean([a for a, _ in r]))
    th = sum(stats.binom.pmf(s_, n, p)*(1-(1-2.0**(-k))**(2.0**(n-s_))) for s_ in range(n+1)); simp.append(th); print('k', k, 'rate', k/n, 'sim success', suc[-1], 'theory', th)
print('1-p', 1-p, 'BSC(p/2) cap (no knowledge / causal)', 1-hb(p/2), 'mean n-s / n', 1-p)
fig, ax = plt.subplots(); ax.plot(np.array(ks)/n, simp, 'k', label='formula'); ax.plot(np.array(ks)/n, suc, 'ro', label='simulation ($300$ memories per point)'); ax.axvline(1-p, color='b', ls='-.', label='$1-p=0.9$ (encoder knows defects)'); ax.axvline(1-hb(p/2), color='g', ls='--', label='$1-h_b(p/2)=0.714$ (no knowledge)')
ax.set_xlabel('rate $k/n$ (bit per cell)'); ax.set_ylabel('probability that writing succeeds'); ax.legend(fontsize=8, loc='lower left'); fs.save(fig, 'ch05_more6_stuck', params=dict(n=n, p=p))
# ---- N2 feedback
dl = 0.11; C = 1-hb(dl); M = 2**12; eps = 1e-3
def run(rng):
    post = np.full(M, 1/M); true = rng.integers(M); N = 0
    while post.max() < 1-eps:
        order = np.argsort(-post); cs = np.cumsum(post[order]); k = max(1, int(np.searchsorted(cs, 0.5, side='right'))); A = np.zeros(M, bool); A[order[:k]] = True  # greedy half-mass set sent as 1
        x = A[true]; y = x ^ (rng.random() < dl)
        like = np.where(A == y, 1-dl, dl); post = post*like; post /= post.sum(); N += 1
        if N > 2000: break
    return N, post.argmax() == true
res = [run(rng) for _ in range(1500)]; Ns = np.array([r[0] for r in res]); ok = np.array([r[1] for r in res])
print('feedback: mean N', Ns.mean(), 'std', Ns.std(), 'error', 1-ok.mean(), 'min/max', Ns.min(), Ns.max(), 'log2M/C', 12/C, '(log2M+log2(1/eps))/C', (12+np.log2(1/eps))/C)
V = dl*(1-dl)*np.log2((1-dl)/dl)**2; print('dispersion V', V)
from scipy.optimize import brentq
def logM(nn, e): return nn*C-np.sqrt(nn*V)*stats.norm.isf(e)+0.5*np.log2(nn)
nstar = brentq(lambda nn: logM(nn, 1e-3)-12, 5, 500); print('normal approx fixed length n for M=4096 eps=1e-3', nstar, 'no log term', brentq(lambda nn: nn*C-np.sqrt(nn*V)*stats.norm.isf(1e-3)-12, 5, 500))
fig, ax = plt.subplots(); ax.hist(Ns, bins=np.arange(Ns.min()-0.5, Ns.max()+1.5, 1), color='0.75', edgecolor='k'); ax.axvline(Ns.mean(), color='r', ls='--', label='feedback mean $%.1f$' % Ns.mean()); ax.axvline(nstar, color='b', ls='-.', label='fixed length, normal approx. $%.0f$' % nstar); ax.axvline(12/C, color='g', ls=':', label='$\\log_2M/C=%.0f$' % (12/C))
ax.set_xlabel('number of channel uses until the decoder stops'); ax.set_ylabel('number of runs (of 1500)'); ax.legend(fontsize=8); fs.save(fig, 'ch05_more6_feedback', params=dict(M=M, delta=dl, eps=eps))
# ---- N3 EPI bounds
def hnoise(pdf, lo, hi, N=400001):
    z = np.linspace(lo, hi, N); f = pdf(z); m = f > 0; return -np.trapz(f[m]*np.log2(f[m]), z[m])
sig = 1.0
noises = {'Laplace': (lambda z: np.exp(-np.sqrt(2)*np.abs(z)/sig)/(np.sqrt(2)*sig), -40, 40), 'uniform': (lambda z: np.where(np.abs(z) <= np.sqrt(3)*sig, 1/(2*np.sqrt(3)*sig), 0.), -3, 3), 'Gaussian': (lambda z: stats.norm.pdf(z, 0, sig), -12, 12)}
Hn = {}; NEP = {}
for k, (f, lo, hi) in noises.items(): Hn[k] = hnoise(f, lo, hi); NEP[k] = 2**(2*Hn[k])/(2*np.pi*np.e); print(k, 'h bits', Hn[k], 'entropy power', NEP[k])
print('Laplace N_EP closed form e/pi', np.e/np.pi, 'uniform 6/(pi e)', 6/(np.pi*np.e))
def MI_gauss_input(noise, P):
    f, lo, hi = noises[noise]; y = np.linspace(-14-np.sqrt(P)*8, 14+np.sqrt(P)*8, 200001); dy = y[1]-y[0]; z = np.linspace(lo, hi, 20001); dz = z[1]-z[0]
    # pdf of Y=X+Z by convolution: p_Y(y)=int f(z) N(y-z;0,P) dz  (use FFT-free direct on coarse grid)
    ys = np.linspace(-6*np.sqrt(P+1)-6, 6*np.sqrt(P+1)+6, 4001); zz = np.linspace(max(lo, -30), min(hi, 30), 6001); fz = f(zz)
    py = np.array([np.trapz(fz*stats.norm.pdf(yv-zz, 0, np.sqrt(P)), zz) for yv in ys]); m = py > 1e-300
    return -np.trapz(py[m]*np.log2(py[m]), ys[m])-Hn[noise]
print('P, Gaussian-noise C, noise, lower, MI(Gaussian input), upper')
rows = []
for P in [0.1, 1, 10, 100]:
    cg = 0.5*np.log2(1+P/sig**2)
    for k in ['Laplace', 'uniform']:
        lo_ = 0.5*np.log2(1+P/NEP[k]); up = 0.5*np.log2((P+sig**2)/NEP[k]); mi = MI_gauss_input(k, P); print(P, round(cg, 4), k, round(lo_, 4), round(mi, 4), round(up, 4)); rows.append((P, k, cg, lo_, mi, up))
Pg = np.logspace(-1, 2, 40); fig, ax = plt.subplots()
ax.semilogx(Pg, 0.5*np.log2(1+Pg), 'k', label='Gaussian noise'); ax.semilogx(Pg, 0.5*np.log2(1+Pg/NEP['Laplace']), 'r--', label='Laplace noise, lower bound'); ax.semilogx(Pg, 0.5*np.log2((Pg+1)/NEP['Laplace']), 'b-.', label='Laplace noise, upper bound')
ax.semilogx(Pg, 0.5*np.log2(1+Pg/NEP['uniform']), 'c:', label='uniform noise, lower bound'); ax.semilogx(Pg, 0.5*np.log2((Pg+1)/NEP['uniform']), 'm', ls=LS[4], label='uniform noise, upper bound')
ax.set_xlabel('signal-to-noise ratio $P/\\sigma^2$'); ax.set_ylabel('capacity (bit per real use)'); ax.legend(fontsize=7.5, loc='upper left'); fs.save(fig, 'ch05_more6_epi')
# ---- N4 bursts
snrs = [0.1, 1, 10, 100]; bet = np.logspace(0, 2, 200); fig, ax = plt.subplots()
for s, c, l in zip(snrs, 'krbc', LS): ax.semilogx(bet, np.log2(1+bet*s)/bet/np.log2(1+s), c, ls=l, label='SNR $=%g$' % s)
ax.set_xlabel(r'burst factor $\beta$ (power $\beta P$, duty cycle $1/\beta$)'); ax.set_ylabel('rate relative to constant power'); ax.legend(); fs.save(fig, 'ch05_more6_bursts')
for s in snrs: print('SNR', s, 'const', np.log2(1+s), [(b, np.log2(1+b*s)/b, np.log2(1+b*s)/b/np.log2(1+s)) for b in [2, 4, 10]], 'low-snr limit', s/np.log(2))
# ---- I1 AWGN
sd = np.linspace(-10, 40, 400); snr = 10**(sd/10); Cc = 0.5*np.log2(1+snr)
for d in [0, 10, 20, 30]: print('dB', d, 'C', 0.5*np.log2(1+10**(d/10)), 'asym hi', 0.5*np.log2(10**(d/10)), 'lo', 10**(d/10)/(2*np.log(2)))
print('telephone W=3000, SNR 30dB:', 3000*np.log2(1001), 'bit/s; 6.02 dB per bit; C(1)-C(0)', 0.5*np.log2(2))
print('dB per bit at high SNR', 10*np.log10(4)); 
fig, ax = plt.subplots(); ax.plot(sd, Cc, 'k', label=r'$\frac{1}{2}\log_2(1+\mathrm{SNR})$'); ax.plot(sd, 0.5*np.log2(snr), 'r--', label=r'high SNR: $\frac{1}{2}\log_2\mathrm{SNR}$'); ax.plot(sd, snr/(2*np.log(2)), 'b-.', label=r'low SNR: $\mathrm{SNR}/(2\ln2)$'); ax.set_ylim(0, 6); ax.set_xlabel('SNR (dB)'); ax.set_ylabel('capacity (bit per real use)'); ax.legend(fontsize=8); fs.save(fig, 'ch05_more6_awgn')
# ---- I2 Costa
P, N = 10.0, 1.0
def R(al, Q): return 0.5*np.log2(P*(P+Q+N)/(P*Q*(1-al)**2+N*(P+al**2*Q)))
als = np.linspace(0, 1.2, 400); fig, ax = plt.subplots()
for Q, c, l in zip([0.0, 10.0, 100.0], 'krb', LS): ax.plot(als, R(als, Q), c, ls=l, label='$Q=%g$' % Q)
ax.axvline(P/(P+N), color='0.5', ls=':'); ax.set_xlabel(r'auxiliary coefficient $\alpha$'); ax.set_ylabel('achievable rate (bit per use)'); ax.legend(); fs.save(fig, 'ch05_more6_costa')
for Q in [0, 10, 100, 1000]: print('Q', Q, 'R(a*)', R(P/(P+N), Q), 'treat as noise', 0.5*np.log2(1+P/(N+Q)), 'alpha=1', R(1.0, Q) if Q > 0 else None, 'alpha=0', R(0.0, Q), 'Costa', 0.5*np.log2(1+P/N))
# numerical check of the Gaussian formula for I(U;Y)-I(U;S) via covariance matrix MI
def Igauss(c1, c2, c12): return 0.5*np.log2(c1*c2/(c1*c2-c12**2))
Q = 10.0; al = 0.7; vu = P+al**2*Q; print('direct', Igauss(vu, P+Q+N, P+al*Q)-Igauss(vu, Q, al*Q), 'formula', R(al, Q))
