"""Extra figures for chapter 15 (FAQ round)."""
from figstyle import *
rng = np.random.default_rng(1515)
# (a) energy behaviour of divergence / convective / skew-symmetric central discretisations of Burgers
def run(N, form, nu, T, dt, u0):
    h = 2*np.pi/N; ip = lambda u: np.roll(u, -1); im = lambda u: np.roll(u, 1)
    def rhs(u):
        dd = (ip(u*u)-im(u*u))/(4*h); cv = u*(ip(u)-im(u))/(2*h)       # (u^2/2)_x and u u_x
        nl = {'div': dd, 'conv': cv, 'skew': (2*dd+cv)/3}[form]          # 1/3 (u^2)_x + 1/3 u u_x
        return -nl+nu*(ip(u)-2*u+im(u))/h**2
    u = u0.copy(); ts = [0]; es = [0.5*np.sum(u*u)*h]; n = int(T/dt)
    for i in range(1, n+1):
        k1 = rhs(u); k2 = rhs(u+0.5*dt*k1); k3 = rhs(u+0.5*dt*k2); k4 = rhs(u+dt*k3); u = u+dt/6*(k1+2*k2+2*k3+k4)
        if i % 20 == 0:
            ts.append(i*dt); es.append(0.5*np.sum(u*u)*h)
            if not np.isfinite(es[-1]) or es[-1] > 1e6: break
    return np.array(ts), np.array(es), u
def u0f(N): x = np.arange(N)*2*np.pi/N; return np.sin(x)+0.5*np.sin(3*x+1)+0.3*np.sin(7*x)
nu, T = 1e-3, 6.0
ref = run(2048, 'div', nu, T, 2e-4, u0f(2048)); print('ref E end', ref[1][-1], 'E0', ref[1][0])
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8)); out = {}
for f, c, ls in [('div', 'r', '--'), ('conv', 'b', '-.'), ('skew', 'k', '-')]:
    t, e, u = run(48, f, nu, T, 1e-3, u0f(48)); out[f] = (t, e, u); print(f, 'E end', e[-1], 'max', e.max(), 'len', len(t))
    ax[0].plot(t, e/e[0], c, ls=ls, label={'div': 'divergence', 'conv': 'convective', 'skew': 'skew-symmetric'}[f])
ax[0].plot(ref[0], ref[1]/ref[1][0], 'g:', label=r'reference ($N=2048$)'); ax[0].set_xlabel(r'$t$'); ax[0].set_ylabel(r'$E(t)/E(0)$'); ax[0].set_ylim(0, 2.0); ax[0].legend(fontsize=7)
xg = np.arange(48)*2*np.pi/48; xr = np.arange(2048)*2*np.pi/2048
t, e, u = out['skew']; ax[1].plot(xg, u, 'k', marker='o', ms=3, lw=0.8, label='skew-symmetric, $N=48$')
ax[1].plot(xr, ref[2], 'g:', label='reference'); ax[1].set_xlabel(r'$x$'); ax[1].set_ylabel(r'$u(x,t=6)$'); ax[1].legend(fontsize=7)
fig.tight_layout(); save(fig, 'ch15_more_skew', params=dict(N=48, nu=nu, T=T, scheme='2nd-order central + RK4'))
# (b) RK stability regions
x_ = np.linspace(-4, 1.2, 700); y_ = np.linspace(-4, 4, 700); Z = x_[None, :]+1j*y_[:, None]
R = {'RK2': 1+Z+Z**2/2, 'RK3': 1+Z+Z**2/2+Z**3/6, 'RK4': 1+Z+Z**2/2+Z**3/6+Z**4/24}
def ext(p, axis):                      # stability extent on imaginary / negative real axis
    s = np.linspace(0, 6, 60001); z = (1j*s if axis == 'i' else -s); 
    c = {'RK2': [1, 1, .5], 'RK3': [1, 1, .5, 1/6], 'RK4': [1, 1, .5, 1/6, 1/24]}[p]; g = sum(ci*z**i for i, ci in enumerate(c)); ok = np.abs(g) <= 1+1e-12; 
    bad = np.where(~ok)[0]; return s[bad[0]] if len(bad) else s[-1]
for p in R: print(p, 'imag extent', ext(p, 'i'), 'real extent', ext(p, 'r'))
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0))
for (p, c, ls) in [('RK2', 'b', '-.'), ('RK3', 'r', '--'), ('RK4', 'k', '-')]: ax[0].contour(x_, y_, np.abs(R[p]), levels=[1], colors=c, linestyles=ls, linewidths=1.2)
ax[0].plot([], [], 'b-.', label='RK2'); ax[0].plot([], [], 'r--', label='RK3'); ax[0].plot([], [], 'k-', label='RK4')
ax[0].axvline(0, color='0.6', lw=0.5); ax[0].axhline(0, color='0.6', lw=0.5); ax[0].set_xlabel(r'Re$(\lambda\Delta t)$'); ax[0].set_ylabel(r'Im$(\lambda\Delta t)$'); ax[0].legend(fontsize=7, loc='lower left'); ax[0].set_aspect('equal')
# max stable CFL vs scheme (central 2nd order, 4th order central, spectral) for RK3, RK4
th = np.linspace(0, np.pi, 4001)
sym = {'2nd-order central': np.sin(th), '4th-order central': (8*np.sin(th)-np.sin(2*th))/6, 'Fourier spectral': th}
names = list(sym); w = 0.35; xx = np.arange(3)
for j, (p, c) in enumerate([('RK3', 'r'), ('RK4', 'k')]):
    vals = [ext(p, 'i')/s.max() for s in sym.values()]; print(p, dict(zip(names, np.round(vals, 3)))); ax[1].bar(xx+(j-0.5)*w, vals, w, color='w', edgecolor=c, hatch='//' if j else '', label=p)
ax[1].set_xticks(xx); ax[1].set_xticklabels(['2nd central', '4th central', 'spectral'], fontsize=8); ax[1].set_ylabel(r'max stable $c\Delta t/h$'); ax[1].legend(fontsize=7)
fig.tight_layout(); save(fig, 'ch15_more_rk', params=dict(note='stability polynomials of classical RK2/3/4'))
# (c) collocated vs staggered pressure operators
kh = np.linspace(0, np.pi, 400)
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8))
ax[0].plot(kh, kh, 'k', label=r'exact $kh$'); ax[0].plot(kh, np.sin(kh), 'r--', label=r'collocated: $\sin kh$'); ax[0].plot(kh, 2*np.sin(kh/2), 'b-.', label=r'staggered: $2\sin(kh/2)$')
ax[0].set_xlabel(r'$kh$'); ax[0].set_ylabel(r'$\tilde kh$ (pressure gradient)'); ax[0].legend(fontsize=7, loc='upper left')
ax[1].plot(kh, kh**2, 'k', label=r'exact $(kh)^2$'); ax[1].plot(kh, np.sin(kh)**2, 'r--', label=r'collocated $\tilde k^2h^2=\sin^2kh$'); ax[1].plot(kh, 4*np.sin(kh/2)**2, 'b-.', label=r'staggered $4\sin^2(kh/2)$')
ax[1].set_xlabel(r'$kh$'); ax[1].set_ylabel(r'Poisson-operator symbol $\tilde k^2h^2$'); ax[1].legend(fontsize=7, loc='upper left')
fig.tight_layout(); save(fig, 'ch15_more_stagger', params=dict(note='analytic modified wavenumbers'))
# (d) equilibrium wall model: error vs matching height
kap, B = 0.41, 5.2
def reich(yp): return np.log(1+kap*yp)/kap+7.8*(1-np.exp(-yp/11)-yp/11*np.exp(-yp/3))
def solve_ut(U, y, nu, it=None):
    ut = 0.05*U; hist = [ut]
    for _ in range(60):
        f = U/ut-np.log(y*ut/nu)/kap-B; df = -U/ut**2-1/(kap*ut); new = ut-f/df; hist.append(new)
        if abs(new-ut) < 1e-12*abs(ut): ut = new; break
        ut = new
    return ut, hist
nu, ut_true, Retau = 1.5e-5, 0.5, 5000; delta = Retau*nu/ut_true; print('delta', delta)
ym = np.logspace(-3, np.log10(0.5), 80)*delta; ypl = ym*ut_true/nu; Um = ut_true*reich(ypl)
est = np.array([solve_ut(U, y, nu)[0] for U, y in zip(Um, ym)])/ut_true
i = np.argmin(abs(ym/delta-0.02)); print('example y_m/delta', ym[i]/delta, 'y+', ypl[i], 'U', Um[i], 'ratio', est[i])
yE = 2e-3; UE = ut_true*reich(yE*ut_true/nu); utE, hist = solve_ut(UE, yE, nu); print('worked: y=2mm y+', yE*ut_true/nu, 'U', UE, 'ut', utE, 'hist', np.round(hist[:6], 5))
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8))
yy = np.logspace(-1, np.log10(Retau), 300); ax[0].semilogx(yy, reich(yy), 'k', label='Reichardt law'); ax[0].semilogx(yy[yy > 5], np.log(yy[yy > 5])/kap+B, 'r--', label=r'log law $\kappa=0.41$, $B=5.2$')
ax[0].set_xlabel(r'$y^+$'); ax[0].set_ylabel(r'$U^+$'); ax[0].legend(fontsize=7, loc='upper left'); ax[0].set_ylim(0, 30)
ax[1].semilogx(ym/delta, est, 'k'); ax[1].axhline(1, color='0.5', ls=':'); ax[1].axvline(30/Retau, color='r', ls='--'); ax[1].set_xlabel(r'matching height $y_m/\delta$ ($Re_\tau=5000$)'); ax[1].set_ylabel(r'$u_\tau^{\rm model}/u_\tau$'); ax[1].set_ylim(0.6, 1.4)
ax[1].text(30/Retau*1.15, 0.65, r'$y_m^+=30$', fontsize=7, color='r')
fig.tight_layout(); save(fig, 'ch15_more_wallmodel', params=dict(Retau=Retau, kappa=kap, B=B, note='Reichardt profile as synthetic truth, no wake'))
# (e) digital-filter inflow
def digfilt(n, N, rr, Kmax=None):
    K = int(4*n) if Kmax is None else Kmax; k = np.arange(-K, K+1); b = np.exp(-np.pi*k**2/(2*n**2)); b /= np.sqrt(np.sum(b**2))
    return np.convolve(rr, b, mode='same')
Nn = 2**18; rr = rng.standard_normal(Nn); fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.6)); 
for n, c, ls in [(5, 'k', '-'), (15, 'r', '--')]:
    u = digfilt(n, Nn, rr); u = u[1000:-1000]; lag = np.arange(0, 6*n); ac = np.array([np.mean(u[:len(u)-l]*u[l:]) for l in lag])/u.var()
    ax[0].plot(lag/n, ac, c, ls=ls, label=r'$n=%d$' % n); 
    if n == 5: print('n=5 std', u.std(), 'integral scale cells', np.trapezoid(ac[:30])-0.5, 'flatness', np.mean(u**4)/u.var()**2)
lg = np.linspace(0, 6, 200); ax[0].plot(lg, np.exp(-np.pi*lg**2/4), 'b:', label=r'$\mathrm{e}^{-\pi r^2/4n^2}$'); ax[0].set_xlabel(r'lag $r/n$'); ax[0].set_ylabel(r'autocorrelation $R(r)$'); ax[0].legend(fontsize=7)
u = digfilt(15, Nn, rr)[1000:-1000]; ax[1].plot(np.arange(600), u[:600], 'k', lw=0.7); ax[1].set_xlabel('sample index'); ax[1].set_ylabel(r'$u/u_{\rm rms}$')
n = 15; seg = u[:2**17]; P = np.abs(np.fft.rfft(seg))**2/len(seg); fr = np.fft.rfftfreq(len(seg), 1)*2*np.pi; sm = np.convolve(P, np.ones(64)/64, 'same')
ax[2].loglog(fr[1::16], sm[1::16], 'k', label='digital filter'); kk = fr[1::16]; ax[2].loglog(kk, sm[1]*np.exp(-kk**2*n**2/np.pi)*1.0, 'r--', label=r'$\propto\mathrm{e}^{-k^2n^2/\pi}$'); ax[2].loglog(kk[kk > 0.02], 3e1*kk[kk > 0.02]**(-5/3), 'b:', label=r'$k^{-5/3}$')
ax[2].set_ylim(1e-8, 1e3); ax[2].set_xlabel(r'$k$ (rad/sample)'); ax[2].set_ylabel(r'$E(k)$'); ax[2].legend(fontsize=6, loc='lower left')
fig.tight_layout(); save(fig, 'ch15_more_digfilt', params=dict(n=[5, 15], N=Nn))
# Cholesky example
Rm = np.array([[1.0, -0.4, 0], [-0.4, 0.5, 0], [0, 0, 0.7]]); A = np.linalg.cholesky(Rm); print('chol', A.round(4)); 
z = rng.standard_normal((3, 400000)); v = A@z; print('check cov', np.cov(v).round(3))
# (f) cells per delta^2
Ret = np.logspace(2, 6, 100)
fig, ax = plt.subplots(1, 1, figsize=(4.6, 3.0))
ax[0 if False else 0] if False else None
ax.loglog(Ret, Ret**2/(10*5), 'k', label=r'DNS: $\Delta x^+=10,\ \Delta z^+=5$'); ax.loglog(Ret, Ret**2/(50*15), 'r--', label=r'wall-resolved LES: $\Delta x^+=50,\ \Delta z^+=15$'); ax.loglog(Ret, 20.**2*np.ones_like(Ret), 'b-.', label=r'wall-modelled LES: $\Delta=\delta/20$')
for rv in (1e3, 1e5): ax.axvline(rv, color='0.6', ls=':')
ax.set_xlabel(r'friction Reynolds number $Re_\tau=u_\tau\delta/\nu$'); ax.set_ylabel(r'wall-parallel cells per $\delta^2$'); ax.legend(fontsize=7, loc='upper left')
fig.tight_layout(); save(fig, 'ch15_more_counts', params=dict(note='counting argument'))
for rv in (1e3, 5e3, 1e5): print(rv, rv**2/50, rv**2/750, 400)
