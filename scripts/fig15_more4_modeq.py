"""ch15 more4: modified equation / numerical viscosity of upwind schemes: pulse advection test and effective viscosity nu_eff(k)."""
from figstyle import *
c, Lbox, N = 1.0, 2.0, 400; h = Lbox/N; x = (np.arange(N)+0.5)*h-1.0; s0 = 0.08; T = 0.5
u0 = lambda xx: np.exp(-(xx % Lbox - 1.0 + 1.0*0)**2/(2*s0**2)) if False else np.exp(-((xx+1.0) % Lbox-1.0)**2/(2*s0**2))
ex = lambda t: u0(x-c*t)
var = lambda u: np.sum(u*(x-np.sum(u*x)/np.sum(u))**2)/np.sum(u)
sig = 0.5; dt = sig*h/c; n = int(round(T/dt))
def d_up1(u): return (u-np.roll(u, 1))/h
def d_up3(u): return (np.roll(u, 2)-6*np.roll(u, 1)+3*u+2*np.roll(u, -1))/(6*h)
def d_c2(u): return (np.roll(u, -1)-np.roll(u, 1))/(2*h)
def euler(u, d): return u-c*dt*d(u)
def rk3(u, d):
    f = lambda v: -c*d(v); a = u+dt*f(u); b = 0.75*u+0.25*(a+dt*f(a)); return u/3+2/3*(b+dt*f(b))
res = {}
for name, step, d in (('upwind1 (Euler)', euler, d_up1), ('upwind3 (RK3)', rk3, d_up3), ('central2 (RK3)', rk3, d_c2)):
    u = u0(x).copy()
    for _ in range(n): u = step(u, d)
    res[name] = u
v0 = var(u0(x)); print('initial variance %.6f (s0^2=%.6f)' % (v0, s0**2))
nu1 = c*h/2*(1-sig); print('predicted nu_num upwind1 = %.3e ; predicted variance after T: %.6f ; measured %.6f ; exact %.6f' % (nu1, v0+2*nu1*T, var(res['upwind1 (Euler)']), var(ex(T))))
print('variance upwind3 %.6f central2 %.6f' % (var(res['upwind3 (RK3)']), var(res['central2 (RK3)'])))
for k_ in (0.3, 1.0, np.pi/2):
    F = (np.exp(-2j*k_)-6*np.exp(-1j*k_)+3+2*np.exp(1j*k_))/6; print('kh=%.3f: nu_eff3/(c h)=%.4f ; series (kh)^2/12=%.4f' % (k_, F.real/k_**2, k_**2/12))
th = np.linspace(0.02, np.pi, 300); F = (np.exp(-2j*th)-6*np.exp(-1j*th)+3+2*np.exp(1j*th))/6
fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.3)); xx = np.linspace(-1, 1, 2000)
ax[0].plot(x, ex(T), 'k-', label='exact'); ax[0].plot(x, res['upwind1 (Euler)'], 'r--', label='1st-order upwind'); ax[0].plot(x, res['upwind3 (RK3)'], 'b-.', label='3rd-order upwind'); ax[0].plot(x, res['central2 (RK3)'], 'g:', label='2nd-order central')
ax[0].set_xlim(0.2, 0.8); ax[0].set_xlabel('$x$ (m)'); ax[0].set_ylabel('$u$'); ax[0].legend(loc='upper right')
ax[1].plot(th, 0.5+0*th, 'r--', label='1st-order upwind'); ax[1].plot(th, F.real/th**2, 'b-.', label='3rd-order upwind'); ax[1].plot(th, th**2/12, 'b:', lw=0.9, label=r'$(\kappa h)^2/12$'); ax[1].plot(th, 0*th, 'g-', label='2nd-order central')
ax[1].set_xlabel(r'$\kappa h$'); ax[1].set_ylabel(r'$\nu_{\rm num}(\kappa)/(c\,h)$'); ax[1].legend(loc='upper left')
fig.tight_layout(); save(fig, 'ch15_more4_modeq', params=dict(N=N, sigma=sig, T=T, s0=s0))
