import numpy as np, figstyle as fs
from scipy.special import exp1, erf
from scipy.stats import norm
plt = fs.plt; LS = fs.LS
def ent(f, dx): f = np.clip(f, 1e-300, None); return -np.sum(f*np.log2(f))*dx
# ---- Q1: worst-case noise
from scipy.signal import fftconvolve
dx = 0.005; snrdB = np.arange(-5, 31, 2.5); res = {'Gaussian': [], 'uniform': [], 'Laplace': []}
for s in snrdB:
    P = 10**(s/10); Lz = 8*np.sqrt(P)+12; z = np.arange(-Lz, Lz, dx); fx = norm.pdf(z, scale=np.sqrt(P))
    noises = {'Gaussian': norm.pdf(z), 'uniform': (np.abs(z) <= np.sqrt(3))/(2*np.sqrt(3)), 'Laplace': np.exp(-np.sqrt(2)*np.abs(z))/np.sqrt(2)}
    for k, fz in noises.items():
        fy = fftconvolve(fx, fz, mode='same')*dx; res[k].append(ent(fy, dx)-ent(fz, dx))
z = np.arange(-30, 30, dx); noises = {'Gaussian': norm.pdf(z), 'uniform': (np.abs(z) <= np.sqrt(3))/(2*np.sqrt(3)), 'Laplace': np.exp(-np.sqrt(2)*np.abs(z))/np.sqrt(2)}
cg = 0.5*np.log2(1+10**(snrdB/10))
for k in res: print('noise', k, 'I at 0,10,20 dB:', [round(res[k][i], 4) for i in (2, 6, 10)])
print('Gaussian formula', [round(cg[i], 4) for i in (2, 6, 10)])
print('h(unif)', ent(noises['uniform'], dx), 'h(Gauss)', ent(noises['Gaussian'], dx), 'h(Lap)', ent(noises['Laplace'], dx), '0.5log2(2 pi e)', 0.5*np.log2(2*np.pi*np.e))
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.1))
for i, (k, st) in enumerate(zip(noises, ['k-', 'r--', 'b-.'])): ax[0].plot(snrdB, res[k], st, label=k)
ax[0].set_xlabel('SNR $P/\\sigma^2$ (dB)'); ax[0].set_ylabel('$I(X;X+Z)$ (bit/use)'); ax[0].legend()
for k, st in zip(['uniform', 'Laplace'], ['r--', 'b-.']): ax[1].plot(snrdB, np.array(res[k])-cg, st, label=k)
ax[1].axhline(0, color='k'); ax[1].set_xlabel('SNR $P/\\sigma^2$ (dB)'); ax[1].set_ylabel('$I-\\frac{1}{2}\\log_2(1+\\mathrm{SNR})$ (bit/use)'); ax[1].legend(loc='center right'); fig.tight_layout(); fs.save(fig, 'ch06_more6_worst')
# ---- Q2: h(X|Y) vs mmse, X uniform
a = np.sqrt(3); x = np.linspace(-a, a, 801); dxx = x[1]-x[0]; sigs = np.logspace(-1.5, 1, 14); gap = []; gapG = []
y = np.linspace(-a-9*sigs.max(), a+9*sigs.max(), 3001); dy = y[1]-y[0]
for s in sigs:
    L = norm.pdf((y[:, None]-x[None])/s)/s; fy = L.sum(1)*dxx/(2*a)
    I = ent(fy, dy)-0.5*np.log2(2*np.pi*np.e*s*s)
    post = L/np.clip(L.sum(1, keepdims=True), 1e-300, None); m = post@x; v = post@x**2-m**2
    mm = np.sum(fy*v)*dy; hxy = np.log2(2*a)-I; bound = 0.5*np.log2(2*np.pi*np.e*mm); gap.append(bound-hxy)
    mg = s*s/(1+s*s); gapG.append(0)
    if abs(s-sigs[5]) < 1e-9 or abs(s-sigs[10]) < 1e-9 or s == sigs[0]: print('sigma', round(s, 3), 'I', round(I, 4), 'h(X|Y)', round(hxy, 4), 'mmse', round(mm, 4), 'bound', round(bound, 4), 'gap', round(bound-hxy, 4))
fig, ax = plt.subplots(); ax.semilogx(sigs, gap, 'ro-', label='uniform $X$'); ax.semilogx(sigs, gapG, 'k--', label='Gaussian $X$ (equality)')
ax.set_xlabel('noise standard deviation $\\sigma$ (m/s)'); ax.set_ylabel('bound minus $h(X|Y)$ (bit)'); ax.legend(); fig.tight_layout(); fs.save(fig, 'ch06_more6_mmse')
# ---- Q3: amplitude-limited capacity (Blahut-Arimoto)
def ba_cap(A, nx=161, it=800):
    xs = np.linspace(-A, A, nx); ys = np.linspace(-A-8, A+8, 1000); dy = ys[1]-ys[0]
    W = norm.pdf(ys[None]-xs[:, None])*dy; W /= W.sum(1, keepdims=True); p = np.ones(nx)/nx
    for _ in range(it):
        q = p@W; d = np.sum(W*np.log(np.clip(W, 1e-300, None)/np.clip(q[None], 1e-300, None)), 1); p = p*np.exp(d); p /= p.sum()
    q = p@W; d = np.sum(W*np.log(np.clip(W, 1e-300, None)/np.clip(q[None], 1e-300, None)), 1); return (p@d)/np.log(2), xs, p
As = np.array([0.5, 1, 2, 3, 4, 6, 8]); Cs = []
for A in As:
    c, xs, p = ba_cap(A); Cs.append(c); print('A', A, 'C_amp', round(c, 4), 'power-bound', round(0.5*np.log2(1+A*A), 4), 'high-A asym', round(0.5*np.log2(2*A*A/(np.pi*np.e)), 4), 'mass points', int(np.sum(p > 0.01)), 'nominal 2-PAM', end=' ')
    pe = norm.sf(A); print(round(1-(-(pe*np.log2(pe) if pe > 0 else 0)-(1-pe)*np.log2(1-pe)), 4))
Ag = np.linspace(0.3, 8, 100); c3, xs3, p3 = ba_cap(3.0)
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.1)); ax[0].plot(Ag, 0.5*np.log2(1+Ag**2), 'k-', label='$\\frac{1}{2}\\log_2(1+A^2/\\sigma^2)$'); ax[0].plot(Ag, 0.5*np.log2(2*Ag**2/(np.pi*np.e)), 'b:', label='high-$A$ asymptote')
ax[0].plot(As, Cs, 'ro', label='Blahut--Arimoto'); ax[0].set_xlabel('$A/\\sigma$'); ax[0].set_ylabel('capacity (bit/use)'); ax[0].set_ylim(0, 3); ax[0].legend()
ax[1].vlines(xs3, 0, p3, color='r'); ax[1].plot(xs3, p3, 'ro', ms=3); ax[1].set_xlabel('input amplitude $x/\\sigma$ ($A/\\sigma=3$)'); ax[1].set_ylabel('optimal probability'); fig.tight_layout(); fs.save(fig, 'ch06_more6_amp')
# ---- Q4: fading / Jensen
snr = 10.0; g = np.random.default_rng(1).exponential(size=2000000)
erg = np.mean(0.5*np.log2(1+snr*g)); ex = 0.5*np.log2(np.e)*np.exp(1/snr)*exp1(1/snr)
print('static', 0.5*np.log2(1+snr), 'ergodic MC', erg, 'exact', ex)
for eps in (0.1, 0.01): ge = -np.log(1-eps); R = 0.5*np.log2(1+snr*ge); print('outage', eps, 'R', R, 'MC check P(C<R)', np.mean(0.5*np.log2(1+snr*g) < R))
sd = np.logspace(-1, 2, 40); st = 0.5*np.log2(1+sd); ergc = 0.5*np.log2(np.e)*np.exp(1/sd)*exp1(1/sd)
fig, ax = plt.subplots(); ax.semilogx(10*np.log10(sd), st, 'k-', label='no fading'); ax.semilogx(10*np.log10(sd), ergc, 'r--', label='ergodic, Rayleigh')
ax.semilogx(10*np.log10(sd), 0.5*np.log2(1-sd*np.log(0.99)+1), 'b-.', label='1% outage'); ax.set_xscale('linear'); ax.set_xlabel('average SNR (dB)'); ax.set_ylabel('rate (bit/use)'); ax.legend(); fig.tight_layout(); fs.save(fig, 'ch06_more6_fading')
# ---- IV1: negative h and quantised entropy
fig, ax = plt.subplots(); ds = np.logspace(-3, 0.5, 36)
for s, st in ((1.0, 'k-'), (0.1, 'r--')):
    H = []
    for D in ds:
        edges = np.arange(-10*s-D, 10*s+2*D, D)/1; pr = np.diff(norm.cdf(edges, scale=s)); pr = pr[pr > 0]; H.append(-np.sum(pr*np.log2(pr)))
    h = 0.5*np.log2(2*np.pi*np.e*s*s); ax.semilogx(ds, H, st, label=f'$H(X_\\Delta)$, $\\sigma={s}$ m/s'); ax.semilogx(ds, np.maximum(h-np.log2(ds), 0), ['k:', 'r:'][s < 1], lw=0.9)
    print('sigma', s, 'h', h, 'H at D=1e-2', H[np.argmin(abs(ds-1e-2))], 'h-log2 D', h-np.log2(1e-2))
ax.set_xlabel('bin width $\\Delta$ (m/s)'); ax.set_ylabel('entropy (bit)'); ax.legend(); fig.tight_layout(); fs.save(fig, 'ch06_more6_negh')
# ---- IV2: three derivations
rng = np.random.default_rng(3); n = 100; P = 3.0; s2 = 1.0; Z = rng.standard_normal((20000, n))*np.sqrt(s2); X = rng.standard_normal((20000, n))*np.sqrt(P)
print('|Z|^2/n', (Z**2).sum(1).mean()/n, '|Y|^2/n', ((X+Z)**2).sum(1).mean()/n, 'std of |Y|^2/n', (((X+Z)**2).sum(1)/n).std(), 'theory', (P+s2)*np.sqrt(2/n))
print('radii', np.sqrt(n*s2), np.sqrt(n*(P+s2)), 'log2 ratio', n*np.log2(np.sqrt((P+s2)/s2)), 'C', 0.5*np.log2(1+P/s2))
