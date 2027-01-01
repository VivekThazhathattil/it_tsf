"""Pass-2 figures for chapter 10: averages/ergodicity, cascade spectrum, wall stress shares, DNS cost, Re-similarity, mixing time."""
from figstyle import *
from scipy.integrate import solve_ivp, trapezoid
rng = np.random.default_rng(1010)
def ou(n, dt, tau, rng, N=1):
    a = np.exp(-dt/tau); x = np.empty((N, n)); x[:, 0] = rng.standard_normal(N)
    for i in range(1, n): x[:, i] = a*x[:, i-1] + np.sqrt(1-a*a)*rng.standard_normal(N)
    return x
# ---- (1) ensemble vs time average, PDF, non-ergodic counter-example
dt, TI, U0, urms = 0.05, 1.0, 5.0, 1.0
x = ou(int(300/dt), dt, TI, rng, 6); t = np.arange(x.shape[1])*dt
fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.5))
for k, (c, ls) in enumerate(zip('krbcm', LS)): ax[0].plot(t[:700], U0+urms*x[k, :700], c, ls=ls, lw=0.7)
t0, T = 15, 10
ax[0].axvline(t0, color='0.4', ls=':'); ax[0].axvspan(t0, t0+T, color='0.9'); ax[0].plot([t0]*5, U0+urms*x[:5, int(t0/dt)], 'ko', ms=3)
ax[0].set_xlim(0, 35); ax[0].set_ylim(1.5, 8.5); ax[0].set_xlabel(r'$t/T_I$'); ax[0].set_ylabel(r'$u$ (m s$^{-1}$)')
ax[0].text(t0+0.4, 1.8, 'time window $T$', fontsize=7); ax[0].text(t0-0.4, 1.8, 'ensemble cut', fontsize=7, ha='right')
u = U0+urms*x.ravel(); h, e = np.histogram(u, bins=40, density=True); xc = 0.5*(e[1:]+e[:-1])
ax[1].plot(xc, h, 'ko', ms=3, label='sampled PDF'); g = np.linspace(0, 10, 200); ax[1].plot(g, np.exp(-(g-U0)**2/2/urms**2)/np.sqrt(2*np.pi)/urms, 'r-', label='Gaussian')
ax[1].axvline(U0, color='b', ls='--', label=r'mean $U$'); ax[1].set_xlabel(r'$u$ (m s$^{-1}$)'); ax[1].set_ylabel('PDF (s m$^{-1}$)'); ax[1].legend(fontsize=7, loc='upper right')
A = rng.standard_normal(4)
for k, a in enumerate(A): ax[2].plot([0, 35], [a, a], color='krbc'[k], ls=LS[k])
ax[2].axhline(0, color='0.5', lw=0.6); ax[2].set_xlim(0, 35); ax[2].set_ylim(-3, 3); ax[2].set_xlabel(r'$t/T_I$'); ax[2].set_ylabel(r'$u(t)=A$')
fig.tight_layout(); print('A =', A.round(2), 'mean =', A.mean().round(2))
save(fig, 'ch10_avgs', params=dict(model='OU surrogate', U=U0, urms=urms, TI=TI, t0=t0, T=T))
# ---- (2) Pope model spectrum: energy and dissipation spectra
def pope(k, L, eta, eps=1.0, C=1.5, p0=2, cL=6.78, beta=5.2, ce=0.40):
    fL = (k*L/np.sqrt((k*L)**2+cL))**(5/3+p0); fe = np.exp(-beta*(((k*eta)**4+ce**4)**0.25-ce))
    return C*eps**(2/3)*k**(-5/3)*fL*fe
nu, eps, L = 1.5e-5, 1.0, 1.0; eta = (nu**3/eps)**0.25; k = np.logspace(-1, 4.3, 3000)
E = pope(k, L, eta); D = 2*nu*k**2*E
print('eta=%.3e L/eta=%.0f; int D dk / eps=%.3f; int E dk=%.3f (3/2 u0^2=1.5)' % (eta, L/eta, trapezoid(D, k)/eps, trapezoid(E, k)))
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9))
ax[0].loglog(k, E, 'k'); kk = k[(k > 3) & (k < 1/(30*eta))]; ax[0].loglog(kk, 1.5*kk**(-5/3)*3, 'r--', label=r'$k^{-5/3}$')
for kv, s in [(1/L, r'$1/L$'), (1/eta, r'$1/\eta$')]: ax[0].axvline(kv, color='0.5', ls=':'); ax[0].text(kv*1.1, 3e-11, s)
ax[0].set_ylim(1e-12, 3); ax[0].set_xlabel(r'wavenumber $k$ (m$^{-1}$)'); ax[0].set_ylabel(r'$E(k)$ (m$^3$ s$^{-2}$)'); ax[0].legend(loc='upper right'); ax[0].text(0.2, 3e-10, 'energy\ncontaining', fontsize=7); ax[0].text(50, 1e-9, 'inertial', fontsize=7); ax[0].text(3000, 1e-6, 'dissipation', fontsize=7)
ax[1].semilogx(k, k*E, 'k', label=r'energy $kE(k)$'); ax[1].semilogx(k, k*D/eps, 'r--', label=r'dissipation $kD(k)/\varepsilon$ ($D=2\nu k^2E$)')
ax[1].set_xlabel(r'wavenumber $k$ (m$^{-1}$)'); ax[1].set_ylabel(r'(m$^2$ s$^{-2}$)'); ax[1].legend(fontsize=7, loc='upper right'); ax[1].set_ylim(0, 1.0)
fig.tight_layout(); save(fig, 'ch10_cascade', params=dict(nu=nu, eps=eps, L=L, model='Pope model spectrum'))
# ---- (3) wall layer: mixing-length + van Driest model, Re_tau = 1000
Ret, kap, A = 1000., 0.41, 26.
def rhs(y, U):
    f = 1-y/Ret; s = 2*f/(1+np.sqrt(1+4*(kap*y*(1-np.exp(-y/A)))**2*f)); return s
yp = np.logspace(-2, np.log10(Ret), 600)
sol = solve_ivp(rhs, (1e-2, Ret), [1e-2], t_eval=yp, rtol=1e-8, atol=1e-10); Up = sol.y[0]; s = rhs(yp, 0)
visc = s/np.maximum(1-yp/Ret, 1e-9)
iy = np.argmin(abs(yp-100)); print('model: viscous share at y+=100 = %.3f (1/(kappa y+)=%.3f); crossover y+(50%%)=%.1f; U+(1000)=%.2f' % (visc[iy], 1/(kap*100), yp[np.argmin(abs(visc-0.5)+(yp>100)*9)], Up[-1]))
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9))
m = yp > 1; ax[0].semilogx(yp, Up, 'k', label='model'); ax[0].semilogx(yp[yp < 15], yp[yp < 15], 'r--', label=r'$U^+=y^+$')
ax[0].semilogx(yp[yp > 20], np.log(yp[yp > 20])/kap+5.2, 'b-.', label=r'$\kappa^{-1}\ln y^++B$'); ax[0].semilogx(yp[yp > 10], 8.74*yp[yp > 10]**(1/7), 'c:', label=r'$8.74\,y^{+1/7}$')
ax[0].set_xlim(1, 1000); ax[0].set_ylim(0, 28); ax[0].set_xlabel(r'$y^+$'); ax[0].set_ylabel(r'$U^+$'); ax[0].legend(fontsize=7, loc='upper left')
tv = s; tt = 1-yp/Ret-s   # share of u_tau^2: viscous s, Reynolds remaining
ax[1].semilogx(yp, 1-yp/Ret, 'k', label=r'total $1-y/h$'); ax[1].semilogx(yp, s, 'r--', label=r'viscous $\mathrm{d}U^+/\mathrm{d}y^+$'); ax[1].semilogx(yp, tt, 'b-.', label=r'Reynolds $-\langle u^\prime v^\prime\rangle^+$')
ax[1].set_xlim(1, 1000); ax[1].set_ylim(0, 1.05); ax[1].set_xlabel(r'$y^+$'); ax[1].set_ylabel(r'stress$/\tau_w$'); ax[1].legend(fontsize=7, loc='lower center', bbox_to_anchor=(0.62, 0.0))
fig.tight_layout(); save(fig, 'ch10_wallstress', params=dict(Re_tau=Ret, kappa=kap, A=A, model='mixing length with van Driest damping'))
# ---- (4) DNS cost
Re = np.logspace(3, 8, 100); N1 = 2*Re**0.75; N = N1**3
fig, ax = plt.subplots(figsize=(4.8, 3.2)); ax.loglog(Re, N, 'k', label=r'grid points $N=8\,\Re_L^{9/4}$'); ax.loglog(Re, N*N1, 'r--', label=r'points $\times$ time steps $\propto\Re_L^{3}$')
pts = [(5e3, 'coffee cup'), (7e4, 'air example'), (1e7, 'rocket plume')]
for R, s_ in pts:
    ax.plot(R, 8*R**2.25, 'bo', ms=4); ax.annotate(s_ + r' ($N=%.0e$)' % (8*R**2.25), (R, 8*R**2.25), textcoords='offset points', xytext=(6, -10), fontsize=7)
    print(s_, 'Re_L=%g L/eta=%.0f N1=%.0f N=%.2e' % (R, R**0.75, 2*R**0.75, 8*R**2.25))
ax.axhline(1e12, color='0.5', ls=':'); ax.text(1.5e3, 1.6e12, r'largest DNS grids today ($\sim10^{12}$)', fontsize=7)
ax.set_xlabel(r'$\Re_L=u_0L/\nu$'); ax.set_ylabel('number of grid points / cost'); ax.legend(fontsize=7.5, loc='lower right'); ax.set_ylim(1e5, 1e28)
save(fig, 'ch10_dnscost', params=dict(rule='box 4L, dx=2eta, L/eta=Re_L^{3/4}'))
# ---- (5) Reynolds-number similarity of spectra
fig, ax = plt.subplots(figsize=(4.8, 3.2)); k = np.logspace(-0.5, 7, 3000)
for ReL, c, ls in [(1e4, 'r', '-'), (1e7, 'b', '--')]:
    eta = ReL**-0.75; E = pope(k, 1.0, eta); ax.loglog(k, E, c, ls=ls, label=r'$\Re_L=10^{%d}$' % np.log10(ReL)); ax.axvline(1/eta, color=c, ls=':', lw=0.8)
    print('ReL=%g k_eta/k_L=%.2e' % (ReL, ReL**0.75))
ax.set_xlim(0.3, 1e7); ax.set_ylim(1e-20, 3); ax.set_xlabel(r'$kL$'); ax.set_ylabel(r'$E(k)/(u_0^2L)$'); ax.legend(loc='upper right')
fig.tight_layout(); save(fig, 'ch10_resim', params=dict(ReL=[1e4, 1e7], model='Pope model spectrum, L=eps=1'))
# ---- (6) mixing time versus size
L = np.logspace(-3, 0, 50); fig, ax = plt.subplots(figsize=(4.6, 3.1))
ax.loglog(L, L**2/1e-9, 'k', label=r'molecular, $L^2/D_m$, $D_m=10^{-9}$ m$^2$/s'); ax.loglog(L, L**2/(0.1*L/2), 'r--', label=r'stirred, $L^2/\nu_T$, $\nu_T=u^\prime\ell$, $u^\prime=0.1$ m/s, $\ell=L/2$')
ax.plot(0.1, 1e7, 'ko', ms=4); ax.plot(0.1, 2.0, 'ro', ms=4); ax.text(0.12, 1e7, r'$10^7$ s', fontsize=8); ax.text(0.12, 1.2, '2 s', fontsize=8)
ax.set_xlabel(r'container size $L$ (m)'); ax.set_ylabel('mixing time (s)'); ax.legend(fontsize=7, loc='upper left'); ax.set_ylim(1e-2, 1e12)
save(fig, 'ch10_mixtime', params=dict(D=1e-9, u=0.1))
