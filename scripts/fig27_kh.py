"""Ch27: Kelvin-Helmholtz: vortex sheet vs tanh layer (Rayleigh eq.), air-water threshold, absolute/convective (GL model)."""
from figstyle import *
from fig27_lib import *
from scipy.optimize import minimize_scalar
N = 140; L = 14.0; D, x = cheb(N); y = L*x; Dy = D/L; D2 = Dy@Dy; U = np.tanh(y); Upp = -2*np.tanh(y)/np.cosh(y)**2
def rayleigh(al):
    Lp = D2-al**2*np.eye(N+1); A = np.diag(U)@Lp-np.diag(Upp); B = Lp.astype(complex)
    for r in (0, N): A[r] = 0; A[r, r] = 1; B[r] = 0
    w, V = sl.eig(A, B); ok = np.isfinite(w); return w[ok], V[:, ok]
als = np.linspace(0.02, 1.1, 55); wi = np.array([ (rayleigh(a)[0].imag*a).max() for a in als]); wi = np.maximum(wi, 0)
r = minimize_scalar(lambda a: -(rayleigh(a)[0].imag*a).max(), bounds=(0.3, 0.6), method='bounded'); print('tanh max omega_i', -r.fun, 'at alpha', r.x)
w, V = rayleigh(r.x); i = np.argmax(w.imag); print('c', w[i]); phi = V[:, i]; np.save('../notes/ch27_kh_phi.npy', np.c_[y, phi])
fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.8))
ax[0].plot(als, als, '--', color='r', label='vortex sheet: $\\sigma=\\alpha$'); ax[0].plot(als, wi, 'k-', label=r'$U=\tanh y$ (Rayleigh)')
ax[0].plot(r.x, -r.fun, 'ko', ms=3); ax[0].set_xlabel(r'$\alpha$ (units of $1/\delta$)'); ax[0].set_ylabel(r'$\sigma/(\Delta U/2\delta)$'); ax[0].legend(fontsize=7, loc='upper left'); ax[0].set_ylim(0, 0.6)
# air-water
rho1, rho2, Tt, g = 1.2, 1000., 0.072, 9.81; k = np.logspace(0, 4, 500)
for dU, ls, c in [(5, ':', 'c'), (6.65, '-.', 'b'), (8, '--', 'r'), (12, '-', 'k')]:
    S = rho1+rho2; disc = (g*k*(rho2-rho1)+Tt*k**3)/S-k**2*rho1*rho2*dU**2/S**2; sig = np.sqrt(np.maximum(-disc, 0)); ax[1].semilogx(k, sig, ls, color=c, label=f'$\\Delta U={dU}\\,$m/s')
ax[1].set_xlabel(r'$k$ (1/m)'); ax[1].set_ylabel(r'$\sigma$ (1/s)'); ax[1].legend(fontsize=6.5); ax[1].set_ylim(0, 400)
dUc = np.sqrt((rho1+rho2)/(rho1*rho2)*2*np.sqrt(g*(rho2-rho1)*Tt)); print('dUc', dUc, 'kc', np.sqrt(g*(rho2-rho1)/Tt))
save(fig, 'ch27_kh', params=dict(N=N, L=L))
fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.8))
# absolute/convective: GL model sigma(V)=mu-(V-U)^2/(4 gamma)
V = np.linspace(-2.5, 5.5, 300); U0 = 2.0; gam = 1.0
for mu, ls, c, lab in [(0.5, '--', 'b', r'$\mu=0.5$ (convective)'), (1.0, ':', 'k', r'$\mu=1$ (marginal)'), (2.0, '-', 'r', r'$\mu=2$ (absolute)')]:
    ax[0].plot(V, mu-(V-U0)**2/(4*gam), ls, color=c, label=lab)
ax[0].axhline(0, color='gray', lw=0.6); ax[0].axvline(0, color='gray', lw=0.6); ax[0].set_ylim(-1.5, 2.3); ax[0].set_xlabel(r'ray speed $V=x/t$'); ax[0].set_ylabel(r'growth rate along ray $\sigma(V)$'); ax[0].legend(fontsize=6.5, loc='lower center')
# impulse response wavepacket x-t
t = np.linspace(0.05, 6, 300); xg = np.linspace(-8, 14, 400); mu = 0.5
Aa = np.exp(mu*t[:, None])/np.sqrt(4*np.pi*gam*t[:, None])*np.exp(-(xg[None, :]-U0*t[:, None])**2/(4*gam*t[:, None])); ax[1].contourf(xg, t, np.log10(Aa), levels=np.linspace(-1.5, 1.5, 13), cmap='Greys'); 
for mu_, c, ls in [(0.5, 'b', '--'), (2.0, 'r', '-')]:
    ax[1].plot(U0*t-2*np.sqrt(gam*mu_)*t, t, color=c, ls=ls); ax[1].plot(U0*t+2*np.sqrt(gam*mu_)*t, t, color=c, ls=ls)
ax[1].axvline(0, color='k', lw=0.6); ax[1].set_xlim(-8, 14); ax[1].set_ylim(0, 6); ax[1].set_xlabel('$x$'); ax[1].set_ylabel('$t$')
save(fig, 'ch27_abs', params=dict(U0=U0, gamma=gam))
