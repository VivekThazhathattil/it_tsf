import numpy as np, sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
t0 = time.time()
# ---------- A Chebyshev stiffness
def cheb(N):
    x = np.cos(np.pi*np.arange(N+1)/N); c = np.hstack([2, np.ones(N-1), 2])*(-1)**np.arange(N+1)
    X = np.tile(x, (N+1, 1)).T; dX = X-X.T; D = np.outer(c, 1/c)/(dX+np.eye(N+1)); D = D-np.diag(D.sum(1)); return D, x
Ns = np.array([8, 16, 32, 64, 128, 256]); rho2 = []; rho1 = []
for N in Ns:
    D, x = cheb(N); D2 = (D@D)[1:-1, 1:-1]; D1 = D[1:-1, 1:-1]
    rho2.append(np.max(np.abs(np.linalg.eigvals(D2)))); rho1.append(np.max(np.abs(np.linalg.eigvals(D1))))
rho2 = np.array(rho2); rho1 = np.array(rho1)
for N, a, b in zip(Ns, rho1, rho2): print('A N=%d rho(D1)=%.4g rho(D1)/N^2=%.4f rho(D2)=%.5g rho(D2)/N^4=%.5f dymin=%.4g (pi^2/2N^2=%.4g)' % (N, a, a/N**2, b, b/N**4, 1-np.cos(np.pi/N), np.pi**2/2/N**2))
Nc = 128; nu_c = 1/180; Uc = 20.0
r2 = np.interp(Nc, Ns, rho2) if False else rho2[4]; r1 = rho1[4]
dt_d = 2.785/(nu_c*r2); dt_a = 2.83/(Uc*r1); dymin = 1-np.cos(np.pi/Nc)
print('A channel Retau=180, N=128: dt_diff(RK4 explicit)=%.3g (outer units h/u_tau), dt_adv=%.3g, dymin=%.4g h = %.3f wall units; ratio dt_a/dt_d=%.1f' % (dt_d, dt_a, dymin, dymin*180, dt_a/dt_d))
print('A uniform grid h=2/128: rho(D2)=4/h^2=%.4g ; ratio Cheb/uniform=%.0f' % (4*64**2, rho2[4]/(4*64**2)))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].loglog(Ns, rho1, 'k-o', ms=3, label=r'$\rho(D)$'); ax[0].loglog(Ns, rho2, 'r--s', ms=3, label=r'$\rho(D^2)$'); ax[0].loglog(Ns, rho1[-1]*(Ns/Ns[-1])**2, 'b:', label=r'$N^2$'); ax[0].loglog(Ns, rho2[-1]*(Ns/Ns[-1])**4, 'g-.', label=r'$N^4$')
ax[0].set_xticks(Ns); ax[0].set_xticklabels([str(v) for v in Ns]); ax[0].minorticks_off(); ax[0].set_xlabel(r'$N$'); ax[0].set_ylabel('spectral radius'); ax[0].legend(fontsize=8)
D, x = cheb(32); ax[1].semilogy(0.5*(x[:-1]+x[1:]), -np.diff(x), 'r--o', ms=3, label=r'Chebyshev $\Delta y_j$ ($N=32$)'); ax[1].axhline(2/32, color='k', ls='-', label=r'uniform $2/N$'); ax[1].set_xlabel(r'$y/h$'); ax[1].set_ylabel(r'spacing $\Delta y/h$'); ax[1].legend(fontsize=8, loc='lower center')
fig.tight_layout(); fs.save(fig, 'ch15_more6_cheb', params=dict(N=list(Ns)))
# ---------- B MMS
c_, nu_ = 1.0, 0.05; T = 1.0
um = lambda x, t: np.sin(x-0.5*t)*np.exp(-0.3*t)+0.3*np.cos(2*x)
dt_um = lambda x, t: -0.5*np.cos(x-0.5*t)*np.exp(-0.3*t)-0.3*np.sin(x-0.5*t)*np.exp(-0.3*t)
dx_um = lambda x, t: np.cos(x-0.5*t)*np.exp(-0.3*t)-0.6*np.sin(2*x)
dxx_um = lambda x, t: -np.sin(x-0.5*t)*np.exp(-0.3*t)-1.2*np.cos(2*x)
src = lambda x, t: dt_um(x, t)+c_*dx_um(x, t)-nu_*dxx_um(x, t)
def solve(N, bug):
    h = 2*np.pi/N; x = np.arange(N)*h; dt = 2*h*h; ns = int(np.ceil(T/dt)); dt = T/ns
    def rhs(u, t):
        ux = (np.roll(u, -1)-np.roll(u, 1))/(2*h); cc = c_
        if bug == 'upwind_half': ux = np.where(x < np.pi, (u-np.roll(u, 1))/h, ux)
        if bug == 'coef': cc = 1.02*c_
        return -cc*ux+nu_*(np.roll(u, -1)-2*u+np.roll(u, 1))/h**2+src(x, t)
    u = um(x, 0.); t = 0.
    for _ in range(ns):
        k1 = rhs(u, t); k2 = rhs(u+0.5*dt*k1, t+0.5*dt); k3 = rhs(u+0.5*dt*k2, t+0.5*dt); k4 = rhs(u+dt*k3, t+dt); u = u+dt/6*(k1+2*k2+2*k3+k4); t += dt
    return np.max(np.abs(u-um(x, T)))
Nl = [16, 32, 64, 128, 256]; errs = {}
for bug in ('none', 'upwind_half', 'coef'):
    errs[bug] = np.array([solve(N, bug) for N in Nl]); e = errs[bug]
    print('B', bug, 'errors', ['%.3e' % v for v in e], 'orders', ['%.2f' % np.log2(e[i]/e[i+1]) for i in range(len(e)-1)], flush=True)
fig, ax = plt.subplots(figsize=(5.2, 3.4))
for (bug, e), c, ls, lab in zip(errs.items(), 'krb', ['-', '--', '-.'], ['correct', 'one-sided advection on half the domain', r'advection coefficient $1.02c$']): ax.loglog(Nl, e, color=c, ls=ls, marker='o', ms=3, label=lab)
ax.loglog(Nl, errs['none'][0]*(np.array(Nl)/Nl[0])**-2.0, 'g:', label=r'slope $-2$'); ax.set_xticks(Nl); ax.set_xticklabels([str(v) for v in Nl]); ax.minorticks_off(); ax.set_xlabel(r'grid points $N$'); ax.set_ylabel(r'max error at $t=1$'); ax.legend(fontsize=7)
fig.tight_layout(); fs.save(fig, 'ch15_more6_mms', params=dict(nu=nu_, c=c_))
# ---------- C CN vs BE
z = -np.logspace(-3, 3, 400)
nuh, dth = 0.05, 1.0; N = 128; xg = np.arange(N)*2*np.pi/N; kk = np.fft.fftfreq(N, 1/N)
u0 = np.zeros(N); u0[N//2] = 1.0; uh0 = np.fft.fft(u0)
def run(kind, ns):
    zz = -nuh*kk**2*dth
    g = {'exact': np.exp(zz), 'CN': (1+zz/2)/(1-zz/2), 'BE': 1/(1-zz)}[kind]
    return np.fft.ifft(uh0*g**ns).real
for ns in (1, 3, 5):
    for kind in ('exact', 'CN', 'BE'):
        u = run(kind, ns); print('C steps=%d %-5s min=%.4f max=%.4f  sum=%.4f' % (ns, kind, u.min(), u.max(), u.sum()))
print('C z at k=64: %.2f ; g_CN=%.4f g_BE=%.4f exact=%.2e ; g_CN^5=%.4f' % (-nuh*64**2*dth, (1-102.4)/(1+102.4), 1/(1+204.8), np.exp(-204.8), ((1-102.4)/(1+102.4))**5))
for zz in (-0.01, -0.1, -1): print('C accuracy z=%.2f exact=%.6f CN err=%.2e BE err=%.2e' % (zz, np.exp(zz), (1+zz/2)/(1-zz/2)-np.exp(zz), 1/(1-zz)-np.exp(zz)))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].semilogx(-z, np.exp(z), 'k', label='exact'); ax[0].semilogx(-z, (1+z/2)/(1-z/2), 'r--', label='Crank--Nicolson'); ax[0].semilogx(-z, 1/(1-z), 'b-.', label='backward Euler'); ax[0].set_xlabel(r'$-z=\nu k^2\Delta t$'); ax[0].set_ylabel(r'amplification factor $g$'); ax[0].legend(fontsize=8)
for kind, c, ls in (('exact', 'k', '-'), ('CN', 'r', '--'), ('BE', 'b', '-.')): ax[1].plot(xg, run(kind, 3), color=c, ls=ls, label=kind)
ax[1].set_xlabel(r'$x$'); ax[1].set_ylabel(r'$u$ after 3 steps'); ax[1].legend(fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch15_more6_cn', params=dict(nu=nuh, dt=dth))
# ---------- D temporal vs spatial
def D1(u, h, order):
    s = lambda m: np.roll(u, -m)-np.roll(u, m)
    if order == 2: return s(1)/(2*h)
    if order == 4: return (8*s(1)-s(2))/(12*h)
    if order == 6: return (45*s(1)-9*s(2)+s(3))/(60*h)
def rk(u, f, dt, kind):
    if kind == 'RK2': k1 = f(u); return u+dt*f(u+0.5*dt*k1)
    if kind == 'RK3': k1 = f(u); k2 = f(u+0.5*dt*k1); k3 = f(u-dt*k1+2*dt*k2); return u+dt/6*(k1+4*k2+k3)
    if kind == 'RK4': k1 = f(u); k2 = f(u+0.5*dt*k1); k3 = f(u+0.5*dt*k2); k4 = f(u+dt*k3); return u+dt/6*(k1+2*k2+2*k3+k4)
def adv_err(N, so, tk, cfl):
    h = 2*np.pi/N; x = np.arange(N)*h; dt = 2*np.pi/int(np.ceil(2*np.pi/(cfl*h))); ns = int(round(2*np.pi/dt)); u = np.sin(4*x)
    for _ in range(ns): u = rk(u, lambda v: -D1(v, h, so), dt, tk)
    return np.max(np.abs(u-np.sin(4*x)))
Nl2 = [32, 64, 128, 256, 512]; combos = [(2, 'RK4', 0.5), (6, 'RK3', 0.5), (6, 'RK4', 0.5), (4, 'RK2', 0.5)]; E2 = {}
for so, tk, cfl in combos:
    E2[(so, tk)] = np.array([adv_err(N, so, tk, cfl) for N in Nl2]); e = E2[(so, tk)]
    print('D', so, tk, 'cfl', cfl, ['%.2e' % v for v in e], 'orders', ['%.2f' % np.log2(e[i]/e[i+1]) for i in range(len(e)-1)], flush=True)
fig, ax = plt.subplots(figsize=(5.2, 3.4))
for ((so, tk), e), c, ls in zip(E2.items(), 'krbm', ['-', '--', '-.', ':']): ax.loglog(Nl2, e, color=c, ls=ls, marker='o', ms=3, label='%s, $O(h^{%d})$ space, CFL 0.5' % (tk, so))
ax.set_xticks(Nl2); ax.set_xticklabels([str(v) for v in Nl2]); ax.minorticks_off(); ax.set_xlabel(r'grid points $N$'); ax.set_ylabel(r'max error after one period'); ax.legend(fontsize=7, loc='lower left')
fig.tight_layout(); fs.save(fig, 'ch15_more6_order', params=dict(combos=str(combos)))
# ---------- E modified wavenumbers
th = np.linspace(1e-4, np.pi, 4000)
kp = {'central 2': np.sin(th), 'central 4': (8*np.sin(th)-np.sin(2*th))/6, 'central 6': (45*np.sin(th)-9*np.sin(2*th)+np.sin(3*th))/30}
S3 = (np.exp(-2j*th)-6*np.exp(-1j*th)+3+2*np.exp(1j*th))/6; kp3 = -1j*S3
for nm, v in kp.items():
    for tol in (0.01, 0.05):
        i = np.argmax(np.abs(v/th-1) > tol); print('E %s phase error>%.0f%% at kh=%.3f -> %.1f points per wavelength' % (nm, tol*100, th[i], 2*np.pi/th[i]))
for tol in (0.01, 0.05):
    i = np.argmax(np.abs(kp3.real/th-1) > tol); print('E upwind3 phase error>%.0f%% at kh=%.3f -> %.1f ppw' % (tol*100, th[i], 2*np.pi/th[i]))
for q in (np.pi/8, np.pi/4, np.pi/2): j = np.argmin(abs(th-q)); print('E upwind3 kh=%.3f Re=%.4f Im=%.4f damping per unit (c k_i t): exp(Im*kh*...)' % (th[j], kp3.real[j], kp3.imag[j]))
j = np.argmin(abs(th-np.pi/4)); print('E upwind3: amplitude factor per wavelength travelled exp(2pi*Im(k_i)/k)= %.4f at kh=pi/4' % np.exp(2*np.pi*kp3.imag[j]/th[j]))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].plot(th, th, color='g', ls=':', label='exact'); 
for (nm, v), c, ls in zip(kp.items(), 'krb', ['-', '--', '-.']): ax[0].plot(th, v, color=c, ls=ls, label=nm)
ax[0].plot(th, kp3.real, 'm-', lw=1, label='upwind 3 (Re)'); ax[0].set_xlabel(r'$kh$'); ax[0].set_ylabel(r'$\mathrm{Re}\,k^\prime h$'); ax[0].legend(fontsize=7)
ax[1].plot(th, kp3.imag, 'm-', label='upwind 3'); ax[1].plot(th, 0*th, 'k-', label='central (any order)'); ax[1].set_xlabel(r'$kh$'); ax[1].set_ylabel(r'$\mathrm{Im}\,k^\prime h$'); ax[1].legend(fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch15_more6_modwave', params={})
# ---------- F CFL
N = 200; h = 2*np.pi/N; x = np.arange(N)*h; u00 = np.exp(-((x-np.pi)/0.4)**2); rng = np.random.default_rng(0); u00 = u00+1e-8*rng.standard_normal(N)
def evolve(scheme, cfl, nst=1200):
    dt = cfl*h; u = u00.copy(); mx = [np.max(np.abs(u))]
    for _ in range(nst):
        if scheme == 'upwind-Euler': u = u-cfl*(u-np.roll(u, 1))
        elif scheme == 'central-Euler': u = u-cfl/2*(np.roll(u, -1)-np.roll(u, 1))
        else: u = rk(u, lambda v: -(np.roll(v, -1)-np.roll(v, 1))/(2*h), dt, 'RK3')
        mx.append(np.max(np.abs(u)))
        if mx[-1] > 1e30: break
    return np.array(mx)
runs = {}
for scheme, cfls in (('upwind-Euler', (0.5, 0.9, 1.0, 1.1)), ('central-Euler', (0.1, 0.5)), ('central-RK3', (1.5, 1.7, 1.8))):
    for cfl in cfls:
        mx = evolve(scheme, cfl); runs[(scheme, cfl)] = mx; print('F %-14s CFL=%.1f steps=%d max|u| final=%.3g' % (scheme, cfl, len(mx)-1, mx[-1]))
g = lambda th, cfl: np.abs(1+(-1j*cfl*np.sin(th))+(-1j*cfl*np.sin(th))**2/2+(-1j*cfl*np.sin(th))**3/6); 
for cfl in (1.7, 1.73, 1.74, 1.8): print('F RK3+central2 max|g| at CFL=%.2f : %.5f (sqrt3=%.4f)' % (cfl, g(th, cfl).max(), np.sqrt(3)))
fig, ax = plt.subplots(figsize=(5.2, 3.4))
for ((sc, cfl), mx), c, ls in zip(runs.items(), 'krbcmgkrbcm', ['-', '--', '-.', ':']*3):
    if (sc, cfl) in (('upwind-Euler', 0.9), ('upwind-Euler', 1.0), ('upwind-Euler', 1.1), ('central-Euler', 0.5), ('central-RK3', 1.7), ('central-RK3', 1.8)):
        ax.semilogy(np.arange(len(mx)), np.maximum(mx, 1e-12), color=c, ls=ls, label='%s, CFL %.1f' % (sc, cfl))
ax.set_ylim(1e-3, 1e12); ax.set_xlabel('time step'); ax.set_ylabel(r'$\max_j|u_j|$'); ax.legend(fontsize=7, loc='center left', bbox_to_anchor=(1.01, 0.5))
fig.tight_layout(); fs.save(fig, 'ch15_more6_cfl', params={})
print('total', time.time()-t0)
