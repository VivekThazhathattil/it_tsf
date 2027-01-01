import numpy as np, figstyle as fs
from scipy import integrate
plt = fs.plt; LS = fs.LS; L2 = np.log(2)
# ---- Q1 mixing layer production
Ub, dU, dd = 10.0, 4.0, 0.02   # mean speed, speed difference, d(delta)/dx with U=Ub+dU/2 tanh(y/delta)
F = lambda e: e*np.tanh(e)-np.log(np.cosh(e)); tau = lambda e: Ub*dU/2*dd*(L2-F(e)); eta = np.linspace(-5, 5, 1001)
tmax = tau(0.0); print('tau_max', tmax, '/dU^2', tmax/dU**2)
dwo = 0.10; delta = dwo/2; gm = dU/(2*delta); print('max dU/dy', gm, 'nuT', tmax/gm, 'ratio to nu', tmax/gm/1.5e-5, 'nuT/(dU dwo)', tmax/gm/(dU*dwo))
I = integrate.quad(lambda e: (L2-F(e))/np.cosh(e)**2, -30, 30)[0]; Pint = Ub*dU**2*dd*I/4
print('I', I, 'int P dy', Pint, 'mean eps = Pint/dwo', Pint/dwo, 'eps dwo/dU^3', Pint/dU**3, 'tau check: int tau deta', integrate.quad(tau, -30, 30)[0])
# check dtau/deta = -Ub dU/2 dd * eta sech^2 numerically
de = 1e-5; print('deriv check', (tau(1.0+de)-tau(1.0-de))/(2*de), -Ub*dU/2*dd*1.0/np.cosh(1.0)**2)
P = tau(eta)/np.cosh(eta)**2
print('P peak at', eta[np.argmax(P)], 'P_max', P.max()*gm/1, 'm2/s3')
fig, ax = plt.subplots(); ax.plot(eta, tau(eta)/tmax, 'k-', label='$-\\overline{u\'v\'}/\\tau_{\\max}$'); ax.plot(eta, 1/np.cosh(eta)**2, 'r--', label='$(\\mathrm{d}U/\\mathrm{d}y)/(\\mathrm{d}U/\\mathrm{d}y)_{\\max}$')
ax.plot(eta, P/P.max(), 'b-.', label='production $P/P_{\\max}$'); ax.set_xlabel('$\\eta=y/\\delta$'); ax.set_ylabel('normalised profile'); ax.legend(fontsize=8); fig.tight_layout(); fs.save(fig, 'ch10_more5_prod', params=dict(Ub=Ub, dU=dU, ddelta_dx=dd))
# ---- Q2 averaging vs filtering
rng = np.random.default_rng(4); N = 512; M = 2000; k = np.fft.rfftfreq(N, 1/N); x = np.arange(N)/N*2*np.pi
amp = np.zeros_like(k); amp[1:] = k[1:]**(-5/6)*(k[1:] <= 100)    # E ~ k^-5/3
Ux = 1+0.5*np.sin(x)
SC = 1.0
def real():
    a = amp*(rng.standard_normal(len(k))+1j*rng.standard_normal(len(k))); u = np.fft.irfft(a, N)*N; return u/SC+Ux
SC = np.fft.irfft(amp*(rng.standard_normal(len(k))+1j*rng.standard_normal(len(k))), N).std()*N
for _ in range(1): pass
U = np.array([real() for _ in range(M)])
SC2 = (U-Ux).std(); U = (U-Ux)/SC2+Ux; print('rms fluct', (U-U.mean(0)).std())
def box(u, w): kern = np.zeros(N); kern[:w] = 1/w; kern = np.roll(kern, -(w//2)); return np.real(np.fft.ifft(np.fft.fft(u, axis=-1)*np.fft.fft(kern), axis=-1))
mean = U.mean(0); P1 = mean; P2 = U.mean(0)   # Reynolds average of the averaged field = itself
print('Reynolds: <u\'> max', np.abs((U-mean).mean(0)).max(), 'mean of mean', np.abs(mean-mean).max())
w = 33; ub = box(U, w); ubb = box(ub, w)
print('filter: rms(ubb-ub)/rms(ub-<ub>)', np.sqrt(np.mean((ubb-ub)**2))/np.sqrt(np.mean((ub-ub.mean(0))**2)), 'rms of filtered residual (u-ub)bar', np.sqrt(np.mean((box(U-ub, w))**2)), 'rms(u-ub)', np.sqrt(np.mean((U-ub)**2)), 'rms(ub-mean)', np.sqrt(np.mean((ub-mean)**2)), 'rms(U-mean)', np.sqrt(np.mean((U-mean)**2)))
print('filter width in rad', w/N*2*np.pi, 'cells', w)
fig, axs = plt.subplots(1, 2, figsize=(7.6, 3.1)); u0 = U[0]
axs[0].plot(x, u0, color='0.6', lw=0.7, label='$u$'); axs[0].plot(x, ub[0], 'k-', label='$\\bar u$ (filter once)'); axs[0].plot(x, ubb[0], 'r--', label='$\\bar{\\bar u}$ (twice)'); axs[0].plot(x, mean, 'b:', label='$\\langle u\\rangle$ (ensemble)')
axs[0].set_xlabel('$x$ (rad)'); axs[0].set_ylabel('velocity (m/s)'); axs[0].legend(fontsize=7, loc='upper right', ncol=2); axs[0].set_ylim(-3.2, 5.5); axs[0].set_xlim(0, 2*np.pi)
q = np.linspace(0.01, 6*np.pi, 600); G = np.sin(q/2)/(q/2); axs[1].plot(q/np.pi, G, 'k-', label='$\\hat G$ (one filtering)'); axs[1].plot(q/np.pi, G**2, 'r--', label='$\\hat G^2$ (two filterings)')
axs[1].axhline(1, color='b', ls=':', lw=0.8); axs[1].set_xlabel('$k\\Delta/\\pi$'); axs[1].set_ylabel('transfer function'); axs[1].legend(fontsize=8); fig.tight_layout(); fs.save(fig, 'ch10_more5_filter', params=dict(width_cells=w, N=N, M=M))
# ---- Q3 f-g
def Rij(r, fn, g_fn):
    rr = np.linalg.norm(r); f = fn(rr); g = g_fn(rr); return (f-g)*np.outer(r, r)/rr**2+g*np.eye(3)
fe = lambda r, L=1.0: np.exp(-r/L); fe1 = lambda r, L=1.0: -np.exp(-r/L)/L
ge = lambda r: fe(r)+0.5*r*fe1(r)
fg = lambda r, L=1.0: np.exp(-np.pi*r*r/(4*L*L)); fg1 = lambda r, L=1.0: -np.pi*r/(2*L*L)*np.exp(-np.pi*r*r/(4*L*L)); gg_ = lambda r: fg(r)+0.5*r*fg1(r)
def div(fn, g, p, h=1e-5):
    out = np.zeros(3)
    for j in range(3):
        e = np.zeros(3); e[j] = h; out += (Rij(p+e, fn, g)[:, j]-Rij(p-e, fn, g)[:, j])/(2*h)
    return out
p = np.array([0.4, 0.7, -0.3]); print('div with g=f+rf/2 (exp)', div(fe, ge, p), 'with g=f', div(fe, fe, p), 'gauss', div(fg, gg_, p))
rr = np.linspace(0, 4, 400); print('integral scales: int f', integrate.quad(fe, 0, 60)[0], 'int g', integrate.quad(ge, 0, 60)[0], 'gauss', integrate.quad(fg, 0, 20)[0], integrate.quad(gg_, 0, 20)[0], 'zero g', 2/np.sqrt(np.pi))
fig, ax = plt.subplots(); ax.plot(rr, fe(rr), 'k-', label='$f$, exponential'); ax.plot(rr, ge(rr), 'k--', label='$g=f+\\frac{1}{2}rf\'$'); ax.plot(rr, fg(rr), 'r-', label='$f$, Gaussian-type'); ax.plot(rr, gg_(rr), 'r--', label='$g=f+\\frac{1}{2}rf\'$')
ax.axhline(0, color='0.5', lw=0.6); ax.set_xlabel('$r/L$ ($L$ = longitudinal integral scale)'); ax.set_ylabel('correlation coefficient'); ax.legend(fontsize=8); fig.tight_layout(); fs.save(fig, 'ch10_more5_fg')
# ---- Q4 E11 from E
eps = 1.0; Lk = 1.0; eta_k = 1e-5
E = lambda kk: 1.5*eps**(2/3)*kk**(-5/3)*(kk*Lk/np.sqrt(1+(kk*Lk)**2))**(17/3)*np.exp(-3.0*(kk*eta_k)**(4/3))
k1 = np.logspace(0, 3.5, 70)
def E11(a): return integrate.quad(lambda kk: E(kk)/kk*(1-a*a/kk**2), a, 1e5, limit=500, points=[a*2, a*10, a*100])[0] if a < 1e4 else 0
def E22(a): return 0.5*integrate.quad(lambda kk: E(kk)/kk*(1+a*a/kk**2), a, 1e5, limit=500, points=[a*2, a*10, a*100])[0]
e11 = np.array([E11(a) for a in k1]); e22 = np.array([E22(a) for a in k1]); print('check int E11 = 2/3 K:', integrate.quad(lambda a: E11(a), 0.001, 3000, limit=300)[0], 2/3*integrate.quad(E, 1e-3, 1e4, limit=400)[0])
cmp11 = e11*k1**(5/3); cmp22 = e22*k1**(5/3); i = np.argmin(np.abs(k1-300)); print('plateau E11', cmp11[i], 'E22', cmp22[i], '18/55*1.5', 18/55*1.5, '24/55*1.5', 24/55*1.5, 'ratio', cmp22[i]/cmp11[i])
print('power law check', integrate.quad(lambda s: s**(-8/3)*(1-1/s**2), 1, np.inf)[0], 18/55, integrate.quad(lambda s: 0.5*s**(-8/3)*(1+1/s**2), 1, np.inf)[0], 12/55)
print('wrong C: eps est ratio', (18/55*1.5/1.5)**1.5)
kk = np.logspace(0, 4.0, 300)
fig, axs = plt.subplots(1, 2, figsize=(7.6, 3.1)); axs[0].loglog(kk, E(kk), 'k-', label='$E(k)$'); axs[0].loglog(k1, e11, 'r--', label='$E_{11}(k_1)$'); axs[0].loglog(k1, e22, 'b-.', label='$E_{22}(k_1)$')
axs[0].set_xlabel('wavenumber $k$ or $k_1$ (1/$L$)'); axs[0].set_ylabel('spectrum (units of $\\varepsilon^{2/3}L^{5/3}$)'); axs[0].set_ylim(1e-9, 10); axs[0].legend(fontsize=8, loc='lower left')
axs[1].semilogx(kk, E(kk)*kk**(5/3), 'k-', label='$E\\,k^{5/3}$'); axs[1].semilogx(k1, cmp11, 'r--', label='$E_{11}k_1^{5/3}$'); axs[1].semilogx(k1, cmp22, 'b-.', label='$E_{22}k_1^{5/3}$')
for v, c in [(1.5, 'k'), (18/55*1.5, 'r'), (24/55*1.5, 'b')]: axs[1].axhline(v, color=c, ls=':', lw=0.7)
axs[1].set_xlabel('wavenumber $k$ or $k_1$ (1/$L$)'); axs[1].set_ylabel('compensated spectrum'); axs[1].set_ylim(0, 2.3); axs[1].legend(fontsize=8, loc='upper left', ncol=3, columnspacing=0.8, handlelength=1.5); fig.tight_layout(); fs.save(fig, 'ch10_more5_e11', params=dict(eta_over_L=eta_k))
