import numpy as np, sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
from scipy.special import erfc, comb, exp1, j0
from scipy.optimize import brentq
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
rng = np.random.default_rng(11); t0 = time.time()
Q = lambda x: 0.5*erfc(x/np.sqrt(2))
# ---- A: diversity by simulation
snr_db = np.arange(0, 31, 3); N = 1_000_000
cn = lambda *s: (rng.standard_normal(s)+1j*rng.standard_normal(s))/np.sqrt(2)
def ber(scheme, rho):
    x1 = rng.choice([-1., 1.], N); x2 = rng.choice([-1., 1.], N)
    if scheme == '1x1':
        h = cn(N); y = np.sqrt(rho)*h*x1+cn(N); s = np.real(np.conj(h)*y); return np.mean(np.sign(s) != x1)
    if scheme == '1x2':
        h = cn(2, N); y = np.sqrt(rho)*h*x1+cn(2, N); s = np.real(np.sum(np.conj(h)*y, 0)); return np.mean(np.sign(s) != x1)
    nr = 1 if scheme == '2x1' else 2
    h = cn(nr, 2, N); a = np.sqrt(rho/2)
    y1 = a*(h[:, 0]*x1+h[:, 1]*x2)+cn(nr, N); y2 = a*(-h[:, 0]*x2+h[:, 1]*x1)+cn(nr, N)   # Alamouti over two slots (BPSK: conj(x) = x)
    e1 = np.sum(np.conj(h[:, 0])*y1+h[:, 1]*np.conj(y2), 0); e2 = np.sum(np.conj(h[:, 1])*y1-h[:, 0]*np.conj(y2), 0)
    return 0.5*(np.mean(np.sign(np.real(e1)) != x1)+np.mean(np.sign(np.real(e2)) != x2))
def theory(L, g):  # BPSK, L branches MRC, per-branch average SNR g
    mu = np.sqrt(g/(1+g)); return ((1-mu)/2)**L*sum(comb(L-1+k, k)*((1+mu)/2)**k for k in range(L))
sch = ['1x1', '1x2', '2x1', '2x2']; Ls = dict(zip(sch, [1, 2, 2, 4])); res = {s: [] for s in sch}
for s in sch:
    for d in snr_db:
        rho = 10**(d/10); res[s].append(ber(s, rho))
for s in sch: print('A', s, [float('%.3g' % v) for v in res[s]])
th = {'1x1': lambda r: theory(1, r), '1x2': lambda r: theory(2, r), '2x1': lambda r: theory(2, r/2), '2x2': lambda r: theory(4, r/2)}
rr = 10**(snr_db/10)
for s in sch: print('A theory', s, [float('%.3g' % v) for v in th[s](rr)])
i20, i30 = list(snr_db).index(21), list(snr_db).index(30)
for s in sch:
    v = np.array(th[s](rr)); print('A slope(21-30dB) theory', s, -(np.log10(v[i30])-np.log10(v[i20]))/0.9)
fig, ax = plt.subplots(); fine = np.linspace(0, 30, 200)
for s, c, m, ls in zip(sch, 'krbm', 'osv^', ['-', '--', '-.', ':']):
    ax.semilogy(fine, th[s](10**(fine/10)), color=c, ls=ls, lw=1); ax.semilogy(snr_db, np.where(np.array(res[s]) > 0, res[s], np.nan), color=c, ls='none', marker=m, ms=4, label=s.replace('x', r'$\times$'))
ax.set_xlabel(r'average SNR $\rho$ (dB), total transmit power fixed'); ax.set_ylabel('bit-error probability'); ax.legend(fontsize=8, title=r'$n_t\times n_r$', loc='lower left'); ax.set_ylim(1e-7, 1)
fs.save(fig, 'ch19_more5_alamouti', params=dict(N=N))
# ---- B: random geometric graph connectivity on the unit torus
def pconn(n, c, trials):
    r = np.sqrt((np.log(n)+c)/(np.pi*n)); ok = 0
    for _ in range(trials):
        pts = rng.random((n, 2)); tr = cKDTree(pts, boxsize=1.0); pr = tr.query_pairs(r, output_type='ndarray')
        A = coo_matrix((np.ones(len(pr)), (pr[:, 0], pr[:, 1])), shape=(n, n)); ok += connected_components(A, directed=False)[0] == 1
    return ok/trials
cs = np.arange(-2, 5.1, 1.0); out = {}
for n, tr in ((100, 2000), (400, 1000), (1600, 500)): out[n] = [pconn(n, c, tr) for c in cs]; print('B n', n, [round(v, 3) for v in out[n]])
cf = np.linspace(-2, 5, 100); print('B theory', [round(float(np.exp(-np.exp(-c))), 3) for c in cs])
fig, ax = plt.subplots()
for (n, v), col, m, ls in zip(out.items(), 'rbk', 'osv', ['--', '-.', ':']): ax.plot(cs, v, color=col, ls='none', marker=m, ms=4, label=r'simulation, $n=%d$' % n)
ax.plot(cf, np.exp(-np.exp(-cf)), 'k-', label=r'$\exp(-e^{-c})$'); ax.set_xlabel(r'offset $c$ in $\pi r^2 n=\ln n+c$'); ax.set_ylabel('P(graph connected)'); ax.legend(fontsize=8, loc='lower right')
fs.save(fig, 'ch19_more5_rgg', params=dict(trials='2000,1000,500'))
for n in (100, 10**4, 10**6): print('B r(n) c=0', n, np.sqrt(np.log(n)/(np.pi*n)), 'mean degree', np.log(n))
# ---- C: OFDM design
def ici(fdT):  # in-window variance of a Jakes gain over a symbol of length T
    u = np.linspace(0, 1, 4001); w = 1-u
    return np.array([1-2*np.trapezoid(w*j0(2*np.pi*f*u), u) for f in np.atleast_1d(fdT)])
x = np.logspace(-3, -0.5, 60); ex = ici(x); ap = (np.pi*x)**2/6
print('C check at x=0.0171', ici(0.0171), (np.pi*0.0171)**2/6, ' at 0.0683', ici(0.0683), (np.pi*0.0683)**2/6)
W = 20e6; fD = 333.33; tau = 2e-6; Ncp = int(round(tau*W)); snr = 1000.
Ns = 2**np.arange(5, 14); Tu = Ns/W; xs = fD*Tu; sir = 1/ici(xs); eff = Ns/(Ns+Ncp)*np.log2(1+1/(1/snr+1/sir))
for n_, x_, s_, e_ in zip(Ns, xs, sir, eff): print('C N', n_, 'fD*Tu', round(x_, 4), 'SIR dB', round(10*np.log10(s_), 1), 'overhead', round(Ncp/(n_+Ncp), 3), 'eff', round(e_, 3))
fig, axs = plt.subplots(1, 2, figsize=(7.4, 3.2))
axs[0].semilogx(x, -10*np.log10(ex), 'k-', label='exact (Jakes)'); axs[0].semilogx(x, -10*np.log10(ap), 'r--', label=r'$6/(\pi f_DT_u)^2$'); axs[0].set_xlabel(r'$f_DT_u$'); axs[0].set_ylabel('signal-to-ICI ratio (dB)'); axs[0].legend(fontsize=8)
axs[1].semilogx(Ns, eff, 'k-o', ms=3); axs[1].set_xlabel('number of subcarriers $N$'); axs[1].set_ylabel('spectral efficiency (bit/s/Hz)')
plt.tight_layout(); fs.save(fig, 'ch19_more5_ofdm', params=dict(W=W, fD=fD, tau=tau, snr_db=30))
# ---- D: adaptive modulation
Pe = 1e-3
def thr(M):
    if M == 2: f = lambda g: Q(np.sqrt(2*g))-Pe
    else: f = lambda g: 4*(1-1/np.sqrt(M))*Q(np.sqrt(3*g/(M-1)))-Pe
    return brentq(f, 0.01, 1e5)
Ms = [2, 4, 16, 64, 256]; bs = np.log2(Ms); gth = np.array([thr(M) for M in Ms]); gap = gth/(2**bs-1)
print('D thresholds dB', (10*np.log10(gth)).round(2), 'gap dB', (10*np.log10(gap)).round(2))
def adaptive(gb):
    th = np.append(gth, np.inf); return sum(b*(np.exp(-th[k]/gb)-np.exp(-th[k+1]/gb)) for k, b in enumerate(bs))
erg = lambda gb: np.exp(1/gb)*exp1(1/gb)/np.log(2)
GAP = 10**(0.1*np.mean(10*np.log10(gap[1:])))
def erg_gap(gb, G=GAP):
    from scipy.integrate import quad
    return quad(lambda g: np.log2(1+g/G)*np.exp(-g/gb)/gb, 0, np.inf)[0]
gd = np.arange(5, 36, 1.0); gb = 10**(gd/10)
A_ = np.array([adaptive(g) for g in gb]); E_ = np.array([erg(g) for g in gb]); EG = np.array([erg_gap(g) for g in gb])
for d_ in (10, 20, 30): i = list(gd).index(d_); print('D', d_, 'dB adaptive', round(A_[i], 3), 'ergodic', round(E_[i], 3), 'ergodic with gap', round(EG[i], 3), 'GAP dB', round(10*np.log10(GAP), 2))
fig, ax = plt.subplots()
ax.plot(gd, E_, 'k-', label='ergodic capacity'); ax.plot(gd, EG, 'r--', label=r'ergodic with gap $\Gamma=%.1f$ dB' % (10*np.log10(GAP))); ax.plot(gd, A_, 'b-.', label='adaptive $M\\in\\{2,4,16,64,256\\}$')
ax.set_xlabel('average SNR (dB)'); ax.set_ylabel('spectral efficiency (bit/use)'); ax.legend(fontsize=8, loc='upper left')
fs.save(fig, 'ch19_more5_adapt', params=dict(Pe=Pe))
print('time', time.time()-t0)
