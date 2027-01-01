import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
from figstyle import plt
from scipy.stats import norm, chi2
from scipy.signal import welch, lfilter
rng = np.random.default_rng(22)
# ---- Q1 regression to the mean
rho = .6; M = 200000
x = rng.standard_normal(M); y = rho*x+np.sqrt(1-rho**2)*rng.standard_normal(M)
c = norm.ppf(.95); ex = norm.pdf(c)/.05; sel = x > c
print('c', c, 'E[X|X>c]', ex, 'theory E[Y|sel]', rho*ex, 'sim', y[sel].mean(), 'sim X', x[sel].mean(), 'frac Y>c|sel', (y[sel] > c).mean(), 'frac Y>X|sel', (y[sel] > x[sel]).mean())
rhos = np.linspace(0, 1, 101)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].plot(x[:3000], y[:3000], '.', color='0.7', ms=2); ax[0].plot(x[sel][:300], y[sel][:300], 'r.', ms=3)
xx = np.linspace(-4, 4, 10); ax[0].plot(xx, xx, 'b--', label='$Y=X$'); ax[0].plot(xx, rho*xx, 'k-', label=r'$\mathbb{E}[Y|X]=\rho X$')
ax[0].axvline(c, color='g', ls=':'); ax[0].set_xlim(-4, 4); ax[0].set_ylim(-4, 4); ax[0].set_xlabel('first record $X$'); ax[0].set_ylabel('second record $Y$'); ax[0].legend(loc='upper left')
ax[1].plot(rhos, ex*np.ones_like(rhos), 'b--', label=r'$\mathbb{E}[X\,|\,X>c]$'); ax[1].plot(rhos, rhos*ex, 'k-', label=r'$\mathbb{E}[Y\,|\,X>c]=\rho\,\mathbb{E}[X\,|\,X>c]$')
ax[1].set_xlabel(r'correlation $\rho$'); ax[1].set_ylabel('mean (units of $\\sigma$)'); ax[1].legend(loc='upper left', fontsize=8); ax[1].set_ylim(0, 3.2)
fig.tight_layout(); fs.save(fig, 'ch22_more4_regmean', params=dict(rho=rho, M=M))
# ---- Q2 periodogram vs Welch for AR(1)
phi = .9; N = 4096
def ar1(n): return lfilter([1], [1, -phi], rng.standard_normal(n+500))[500:]
def Strue(f): return 1/np.abs(1-phi*np.exp(-2j*np.pi*f))**2   # unit-variance innovations, one-sided below via factor 2
f0 = 0.1
rel = {}
for Nn in (256, 1024, 4096, 16384):
    v = []
    for _ in range(300):
        s = ar1(Nn); P = np.abs(np.fft.rfft(s))**2/Nn; fr = np.fft.rfftfreq(Nn); j = np.argmin(abs(fr-f0)); v.append(P[j])
    rel[Nn] = np.std(v)/np.mean(v)
print('periodogram std/mean at f=0.1', rel, 'theory 1')
s = ar1(N); fr, P = welch(s, nperseg=N, window='boxcar', noverlap=0, detrend=False); 
K = 16; fr2, W = welch(s, nperseg=N//K, window='hann', noverlap=0, detrend=False)
sc = 2/1.0
relw = []
for Kk in (1, 4, 16, 64):
    v = []
    for _ in range(200):
        s_ = ar1(4096); fq, Wq = welch(s_, nperseg=4096//Kk, window='boxcar', noverlap=0, detrend=False)
        j = np.argmin(abs(fq-f0)); v.append(Wq[j])
    relw.append(np.std(v)/np.mean(v))
print('Welch rel std K=1,4,16,64', relw, 'theory', [1/np.sqrt(k) for k in (1, 4, 16, 64)])
nu = 2*K; lo, hi = nu/chi2.ppf(.975, nu), nu/chi2.ppf(.025, nu); print('CI factors K=16', lo, hi, 'K=1', 2/chi2.ppf(.975, 2), 2/chi2.ppf(.025, 2))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].loglog(fr[1:], P[1:], '-', color='0.7', lw=.6, label='periodogram ($K=1$)'); ax[0].loglog(fr2[1:], W[1:], 'r-', lw=1.2, label='Welch, $K=16$ segments')
ff = np.linspace(.002, .5, 400); ax[0].loglog(ff, 2*Strue(ff), 'k--', label='true spectrum'); ax[0].set_xlabel('frequency $f\\,\\Delta t$'); ax[0].set_ylabel('one-sided spectrum $S(f)$'); ax[0].legend(fontsize=8, loc='lower left')
Ks = np.array([1, 4, 16, 64]); ax[1].loglog(Ks, relw, 'ko', label='simulation'); ax[1].loglog(Ks, 1/np.sqrt(Ks), 'r--', label=r'$1/\sqrt{K}$')
ax[1].set_xlabel('number of averaged segments $K$'); ax[1].set_ylabel('standard deviation / mean'); ax[1].legend()
fig.tight_layout(); fs.save(fig, 'ch22_more4_welch', params=dict(phi=phi, N=N))
# ---- Q3 autocorrelation estimators
Nn = 100; kmax = Nn-1; reps = 400; negb = 0; negu = 0; Rb = np.zeros(kmax+1); Ru = np.zeros(kmax+1)
Ex = lambda s: s
minb = []; minu = []
for _ in range(reps):
    s = Ex(ar1(Nn)); r = np.correlate(s, s, 'full')[Nn-1:]
    b = r/Nn; u = r/(Nn-np.arange(Nn))
    Rb += b/reps; Ru += u/reps
    for est, lst in ((b, minb), (u, minu)):
        full = np.r_[est[:0:-1], est]; S = np.fft.fft(np.r_[est, est[:0:-1]]).real; lst.append(S.min())
minb = np.array(minb); minu = np.array(minu)
print('frac realisations with negative spectrum: biased', (minb < -1e-9).mean(), 'unbiased', (minu < -1e-9).mean())
lag = np.arange(Nn); Rt = phi**lag/(1-phi**2)
print('mean R(10): true', Rt[10], 'biased', Rb[10], 'unbiased', Ru[10], '(1-k/N)R', (1-10/Nn)*Rt[10])
s = Ex(ar1(Nn)); r = np.correlate(s, s, 'full')[Nn-1:]
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].plot(lag, Rt/Rt[0], 'k-', label='true'); ax[0].plot(lag, (r/Nn)/(r[0]/Nn), 'r--', label=r'divide by $N$'); ax[0].plot(lag, (r/(Nn-lag))/(r[0]/Nn), 'b-.', label=r'divide by $N-k$')
ax[0].set_ylim(-1.5, 1.5); ax[0].set_xlabel('lag $k$'); ax[0].set_ylabel(r'normalised autocovariance'); ax[0].legend(loc='lower left')
S_b = np.fft.fft(np.r_[r/Nn, (r/Nn)[:0:-1]]).real; S_u = np.fft.fft(np.r_[r/(Nn-lag), (r/(Nn-lag))[:0:-1]]).real
fq = np.fft.fftfreq(2*Nn-1); o = np.argsort(fq)
ax[1].plot(fq[o], S_b[o], 'r--', label=r'divide by $N$'); ax[1].plot(fq[o], S_u[o], 'b-.', label=r'divide by $N-k$'); ax[1].axhline(0, color='k', lw=.6)
ax[1].set_xlabel('frequency $f\\,\\Delta t$'); ax[1].set_ylabel('spectrum estimate'); ax[1].legend(loc='upper right'); ax[1].set_xlim(-.5, .5)
print('min S_b', S_b.min(), 'min S_u', S_u.min(), 'peak', S_b.max())
fig.tight_layout(); fs.save(fig, 'ch22_more4_acf', params=dict(N=Nn, phi=phi))
# ---- Q4 Bessel
from scipy.special import gammaln
nn = np.arange(2, 41); nu_ = nn-1
c4 = np.sqrt(2/nu_)*np.exp(gammaln(nn/2)-gammaln((nn-1)/2))
print('c4 n=2,5,10,40', c4[0], c4[3], c4[8], c4[-1])
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
for d_, col, ls, lab in ((lambda n: n-1, 'k', '-', r'divisor $n-1$'), (lambda n: n, 'r', '--', r'divisor $n$'), (lambda n: n+1, 'b', '-.', r'divisor $n+1$')):
    dd = d_(nn); mse = (2*nu_+(nu_-dd)**2)/dd**2; ax[0].plot(nn, mse*nn, col+ls[0] if len(ls) == 1 else col+ls, label=lab)
    if d_(5) in (4, 5, 6): print(lab, 'n=5 MSE', (2*4+(4-d_(5))**2)/d_(5)**2)
ax[0].set_xlabel('sample size $n$'); ax[0].set_ylabel(r'$n\,\mathrm{MSE}/\sigma^4$'); ax[0].legend()
ax[1].plot(nn, c4, 'k-', label=r'divisor $n-1$ ($c_4(n)$)'); ax[1].plot(nn, np.sqrt(nu_/nn)*c4, 'r--', label=r'divisor $n$'); ax[1].axhline(1, color='b', ls=':')
ax[1].set_xlabel('sample size $n$'); ax[1].set_ylabel(r'$\mathbb{E}[\hat\sigma]/\sigma$'); ax[1].legend(loc='lower right', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch22_more4_bessel')
# MC check n=5
X = rng.standard_normal((400000, 5)); v1 = X.var(1, ddof=1); v0 = X.var(1, ddof=0)
print('MC n=5: E s^2', v1.mean(), 'E s', np.sqrt(v1).mean(), 'E biased var', v0.mean(), 'MSE ddof1', ((v1-1)**2).mean(), 'MSE ddof0', ((v0-1)**2).mean(), 'MSE n+1', ((X.var(1, ddof=0)*5/6-1)**2).mean())
