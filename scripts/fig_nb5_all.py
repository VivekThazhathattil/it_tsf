"""nb5: figures + printed numbers for OneNote batch nb5."""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs
from figstyle import plt, LS
from scipy.integrate import solve_ivp
from scipy.special import erfc, roots_legendre
rng = np.random.default_rng(5)
# ---------- 1. FTLE Lorenz-63 ----------
s_, r_, b_ = 10., 28., 8/3
def aug(t, y):
    x, yy, z = y[:3]; P = y[3:].reshape(3, 3)
    f = [s_*(yy-x), x*(r_-z)-yy, x*yy-b_*z]
    J = np.array([[-s_, s_, 0], [r_-z, -1, -x], [yy, x, -b_]])
    return np.concatenate([f, (J@P).ravel()])
def lor(t, y): return aug(t, np.concatenate([y, np.eye(3).ravel()]))[:3]
t0 = time.time()
CACHE = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'notes', 'onenote', 'nb5_ftle.npz')
Ts = [0.5, 1., 2., 4.]
if os.path.exists(CACHE):
    d = np.load(CACHE); lam = {T: d[f'T{T}'] for T in Ts}; lam1 = float(d['lam1'])
    for T in Ts:
        a = np.array(lam[T]); print(f'FTLE T={T}: mean {a.mean():.3f} std {a.std():.3f} min {a.min():.3f} max {a.max():.3f} frac<0 {np.mean(a<0):.3f}')
    print('Benettin lambda1 =', round(lam1, 4), ' bits/time =', round(lam1/np.log(2), 3))
else:
    sol = solve_ivp(lor, [0, 30+1200], [1, 1, 1], rtol=1e-9, atol=1e-11, t_eval=np.arange(30, 1230, 1.0))
    pts = sol.y.T[:1000]
    Ts = [0.5, 1., 2., 4.]
    lam = {T: [] for T in Ts}
    for p in pts:
        s = solve_ivp(aug, [0, 4], np.concatenate([p, np.eye(3).ravel()]), rtol=1e-8, atol=1e-10, t_eval=Ts)
        for T, y in zip(Ts, s.y.T):
            lam[T].append(np.log(np.linalg.svd(y[3:].reshape(3, 3), compute_uv=False)[0])/T)
    for T in Ts:
        a = np.array(lam[T]); print(f'FTLE T={T}: mean {a.mean():.3f} std {a.std():.3f} min {a.min():.3f} max {a.max():.3f} frac<0 {np.mean(a<0):.3f}')
    # Benettin long run
    y = np.array([1, 1, 1.]); v = np.array([1., 0, 0]); acc = 0; dt = 0.5; N = 4000
    st = np.concatenate([y, np.eye(3).ravel()])
    yy = solve_ivp(lor, [0, 30], [1, 1, 1], rtol=1e-9, atol=1e-11).y[:, -1]
    for i in range(N):
        s = solve_ivp(aug, [0, dt], np.concatenate([yy, np.eye(3).ravel()]), rtol=1e-9, atol=1e-11)
        yy = s.y[:3, -1]; v = s.y[3:, -1].reshape(3, 3)@v; n = np.linalg.norm(v); acc += np.log(n); v /= n
    lam1 = acc/(N*dt);
    print('Benettin lambda1 =', round(lam1, 4), ' bits/time =', round(lam1/np.log(2), 3))
    np.savez(CACHE, lam1=lam1, **{f'T{T}': np.array(lam[T]) for T in Ts})
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
for T, c, ls in zip([1., 2., 4.], 'rbk', LS):
    ax[0].hist(lam[T], bins=40, range=(-1, 6), density=True, histtype='step', color=c, ls=ls, label=rf'$T={T:g}$')
ax[0].axvline(lam1, color='g', ls=':'); ax[0].set_xlabel(r'finite-time exponent $\lambda_T$'); ax[0].set_ylabel('PDF'); ax[0].legend()
Tg = np.array(Ts); ax[1].loglog(Tg, [np.std(lam[T]) for T in Ts], 'ko-', label='std of $\\lambda_T$')
ax[1].loglog(Tg, np.std(lam[4.])*(Tg/4.)**-0.5, 'r--', label=r'$\propto T^{-1/2}$'); ax[1].set_xlabel('averaging time $T$'); ax[1].set_ylabel('std'); ax[1].legend(); ax[1].set_xticks(Ts); ax[1].set_xticklabels(['0.5','1','2','4']); ax[1].minorticks_off(); ax[1].set_yticks([0.3,0.5,1,2]); ax[1].set_yticklabels(['0.3','0.5','1','2'])
fig.tight_layout(); fs.save(fig, 'ch23_note_ftle', params=dict(sigma=10, r=28, b=8/3, npts=1000, lam1=lam1))
# ---------- 2. Donsker ----------
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
for n, c, ls in zip([10, 100, 10000], 'rbk', LS):
    S = np.concatenate([[0], np.cumsum(rng.choice([-1., 1.], n))])/np.sqrt(n)
    ax[0].plot(np.arange(n+1)/n, S, color=c, ls='-', lw=0.9 if n > 100 else 1.4, label=rf'$n={n}$', drawstyle='steps-post')
ax[0].set_xlabel('time $t$'); ax[0].set_ylabel(r'$S_{\lfloor nt\rfloor}/\sqrt{n}$'); ax[0].set_ylim(-2.1, 1.3); ax[0].legend(loc='lower center', ncol=3, fontsize=7, columnspacing=0.8, handlelength=1.2)
a = np.linspace(0, 3, 61)
ax[1].plot(a, erfc(a/np.sqrt(2)), 'k-', label=r'Brownian: $2P(W_1\geq a)$')
for n, c, m in [(10, 'r', 's'), (100, 'b', 'o'), (1000, 'c', '^')]:
    M = 20000; mx = np.cumsum(rng.choice([-1, 1], (M, n)).astype(np.int8), axis=1, dtype=np.int16).max(axis=1)/np.sqrt(n)
    ax[1].plot(a[::5], [np.mean(mx >= x) for x in a[::5]], c+m, ms=4, ls='none', label=rf'walk, $n={n}$')
    print('Donsker n', n, 'P(max>=1)=', np.mean(mx >= 1.0), ' theory', erfc(1/np.sqrt(2)))
ax[1].set_xlabel('$a$'); ax[1].set_ylabel(r'$P(\max_{t\leq1}W\geq a)$'); ax[1].legend(fontsize=7)
fig.tight_layout(); fs.save(fig, 'ch20_note_donsker', params=dict(M=20000))
# ---------- 3. quadrature & collocation ----------
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
f = np.exp; I = np.e-1/np.e
for n in range(1, 8): xg, wg = roots_legendre(n); print('Gauss n', n, 'err', abs(wg@f(xg)-I))
ns = np.arange(1, 11); eg = []; et = []
for n in ns:
    xg, wg = roots_legendre(n); eg.append(abs(wg@f(xg)-I)+1e-17)
    x = np.linspace(-1, 1, n+1); et.append(abs(np.trapz(f(x), x)-I)+1e-17)
ax[0].semilogy(ns, eg, 'ko-', label='Gauss--Legendre, $n$ points'); ax[0].semilogy(ns+1, et, 'r^--', label='trapezoid, $n+1$ points')
ax[0].set_xlabel('number of function evaluations'); ax[0].set_ylabel('absolute error'); ax[0].legend()
Ns = np.array([4, 6, 8, 10, 12, 16, 24, 32, 48, 64]); es, ef = [], []
for N in Ns:
    x = 2*np.pi*np.arange(N)/N; u = np.exp(np.sin(x)); ex = np.cos(x)*u
    k = np.fft.fftfreq(N, 1/N); k[N//2] = 0 if N % 2 == 0 else k[N//2]
    es.append(np.max(np.abs(np.fft.ifft(1j*k*np.fft.fft(u)).real-ex))+1e-16)
    h = 2*np.pi/N; ef.append(np.max(np.abs((np.roll(u, -1)-np.roll(u, 1))/(2*h)-ex)))
for N, a_, b_ in zip(Ns, es, ef): print('colloc N', N, f'{a_:.2e} {b_:.2e}')
ax[1].loglog(Ns, es, 'ko-', label='Fourier collocation'); ax[1].loglog(Ns, ef, 'r^--', label='central difference'); ax[1].loglog(Ns, 2/Ns**2*8, 'b:', label=r'$\propto N^{-2}$')
ax[1].set_xlabel('grid points $N$'); ax[1].set_ylabel(r'max error of $u_x$'); ax[1].legend(loc='lower left', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch32_note_quadcolloc')
xg, wg = roots_legendre(7); print('nodes7', np.round(xg, 6)); print('w7', np.round(wg, 6)); print('7pt int exp', wg@np.exp(xg), I, abs(wg@np.exp(xg)-I))
# int_0^2 sin(x) via mapping
xx = 1+xg; print('sin 0..2', wg@np.sin(xx), 1-np.cos(2))
# ---------- 4. Gaussian derivatives ----------
from numpy.polynomial.hermite_e import hermeval
x = np.linspace(-5, 5, 600); fig, ax = plt.subplots(figsize=(5.2, 3.3))
for n, c, ls in zip(range(0, 5), 'kbrcm', LS):
    c_ = np.zeros(n+1); c_[n] = 1; y = (-1)**n*hermeval(x, c_)*np.exp(-x**2/2); y = y/np.max(np.abs(y)); ax.plot(x, y, color=c, ls=ls, label=rf'$n={n}$')
    print('He', n, 'zeros', np.round(np.sort(np.polynomial.hermite_e.hermeroots(c_)), 3) if n else '-')
ax.set_xlabel('$x$'); ax.set_ylabel(r'$\mathrm{d}^n g/\mathrm{d}x^n$ (scaled to unit maximum)'); ax.legend(ncol=2); fig.tight_layout(); fs.save(fig, 'ch32_note_gaussderiv')
# ---------- numbers ----------
s = 0.5; print('PCE c_n', [s**n*np.exp(s*s/2)/np.math.factorial(n) for n in range(5)] if hasattr(np,'math') else '')
import math
for s in [0.5, 1.0]:
    m = np.exp(s*s/2); v = np.exp(s*s)*(np.exp(s*s)-1); print('lognormal s', s, 'mean', m, 'var', v, 'FOSM var', s*s, 'rel err var', 1-s*s/v, 'chaos coefs', [round(s**n*m/math.factorial(n), 4) for n in range(5)])
# MC advection
mu, sa, s0, t = 1., 0.2, 0.3, 1.; x0 = 1.0; ex = s0/np.sqrt(s0**2+t**2*sa**2)*np.exp(-(x0-mu*t)**2/(2*(s0**2+t**2*sa**2)))
ex = s0/np.sqrt(s0**2+t**2*sa**2)*np.exp(-(x0-mu*t)**2/(2*(s0**2+t**2*sa**2))); print('MC exact mean at x=1', ex)
for M in [10, 100, 1000, 10000]:
    errs = []
    for _ in range(300):
        a = rng.normal(mu, sa, M); errs.append(np.mean(np.exp(-(x0-a*t)**2/(2*s0**2)))-ex)
    print('MC M', M, 'rms err', np.sqrt(np.mean(np.square(errs))))
a = rng.normal(mu, sa, 200000); y_ = np.exp(-(x0-a*t)**2/(2*s0**2)); print('std of output', y_.std(), 'mean', y_.mean())
# circulant
C = np.array([[2, -1, 0, -1], [-1, 2, -1, 0], [0, -1, 2, -1], [-1, 0, -1, 2]]); print('circ eig', np.round(np.linalg.eigvalsh(C), 6), 'fft', np.round(np.fft.fft([2, -1, 0, -1]).real, 6))
C2 = np.array([[4, 1, 0, 1], [1, 4, 1, 0], [0, 1, 4, 1], [1, 0, 1, 4]]); print('circ2 det', np.linalg.det(C2), np.fft.fft([4, 1, 0, 1]).real, np.prod(np.fft.fft([4, 1, 0, 1]).real))
# uniform vectors
v = rng.normal(size=(100000, 3)); v /= np.linalg.norm(v, axis=1)[:, None]; print('mean unit vec', v.mean(0), '1/sqrt(3N)', 1/np.sqrt(3e5))
# martingale gambler
a_, b_ = 5, 10; w = 0; res = []; T = []
for _ in range(20000):
    x = 0; k = 0
    while -a_ < x < b_: x += 1 if rng.random() < .5 else -1; k += 1
    res.append(x == b_); T.append(k)
print('ruin P(hit +10 first)', np.mean(res), 'theory', a_/(a_+b_), 'E tau', np.mean(T), 'theory', a_*b_)
# quadratic variation & Ito
n = 10000; dW = rng.normal(0, np.sqrt(1/n), n); W = np.concatenate([[0], np.cumsum(dW)]); print('QV', np.sum(dW**2), 'left sum', np.sum(W[:-1]*dW), 'right sum', np.sum(W[1:]*dW), 'W1^2/2', W[-1]**2/2)
# geometric BM exponent
mu, b = 0.1, 0.5; WT = rng.normal(0, np.sqrt(50), 100000); x = np.exp((mu-b*b/2)*50+b*WT); print('GBM median', np.median(x), 'theory', np.exp((mu-b*b/2)*50), 'mean', x.mean(), 'theory mean', np.exp(mu*50), 'frac below1', np.mean(x<1))
# Doob
from scipy.stats import norm
n = 100; lam = 20; print('Doob L2 bound', n/lam**2, 'exact approx', 2*(1-norm.cdf((lam-0.5)/10)) )
print('arcsine P(argmax<=0.1)', 2/np.pi*np.arcsin(np.sqrt(0.1)))
# Markov chain
P = np.array([[.95, .05], [.15, .85]]); print('P^2', P@P)
# fBm corr
print('fBm H=0.7 corr', 2**(2*.7-1)-1)
print('gauss tail', 2*norm.sf(10), 'poisson 1e-4')
# stochastic Burgers
N = 256; xg_ = 2*np.pi*np.arange(N)/N; k = np.fft.fftfreq(N, 1/N); dealias = np.abs(k) < N/3
for nu in [0.05, 0.02]:
    u = np.zeros(N); uh = np.fft.fft(u); dt = 2e-4; sig = 1.0; eps_acc = 0; cnt = 0; E_ = []
    L = -nu*k**2; E1 = np.exp(L*dt)
    def nl(uh):
        u = np.fft.ifft(uh).real; return -0.5j*k*np.fft.fft(u*u)*dealias
    nsteps = int(40/dt)
    for i in range(nsteps):
        # Ito-Euler for noise, ETD-Euler for rest
        uh = E1*(uh+dt*nl(uh)); noise = np.zeros(N, complex); xi = rng.normal()
        uh += E1*0 + (np.fft.fft(sig*np.cos(xg_)*xi*np.sqrt(dt)))
        if i*dt > 10 and i % 50 == 0:
            u = np.fft.ifft(uh).real; ux = np.fft.ifft(1j*k*uh).real; eps_acc += nu*np.mean(ux**2); cnt += 1
    print('stochBurgers nu', nu, 'eps measured', eps_acc/cnt, 'theory sigma^2/4', sig**2/4)
# Gauss-Legendre/Bessel misc
# Kolmogorov fraction
for kk in [0.01, 0.03, 0.1, 0.3]: print('dissip below k eta', kk, 1.5*1.5*kk**(4/3))
print('cascade times', 1/(1-2**(-2/3)), 1/(1-2**(-1/3)))
