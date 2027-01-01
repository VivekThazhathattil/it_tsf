"""Chapter 31 figures (buoyancy, convection, atmosphere, combustion, ocean)."""
from figstyle import *
from scipy.integrate import solve_ivp
from scipy.optimize import fsolve
from scipy.special import erfcinv
al = 0.1
def plume(z, y, N2=0.0):
    Q, M, F = y
    return [2*al*np.sqrt(np.pi*max(M, 1e-30)), F*Q/max(M, 1e-30), -N2*Q]
# ---- (1) forced plume (nondimensional by l_M = M0^{3/4}/F0^{1/2}) : jet -> plume transition
y0 = [1e-2, 1.0, 1.0]
s = solve_ivp(plume, [0, 300], y0, rtol=1e-10, dense_output=True, method='LSODA', max_step=0.05)
z = np.logspace(-2, np.log10(300), 300); Q, M, F = s.sol(z); b = Q/np.sqrt(np.pi*M)
zv = z + 0.0
fig, ax = plt.subplots(1, 2, figsize=(7.4, 2.9))
ax[0].semilogx(z, b/z, 'k-')
ax[0].axhline(2*al, color='r', ls='--', lw=0.9); ax[0].axhline(6*al/5, color='b', ls='-.', lw=0.9)
ax[0].text(0.03, 2*al+0.008, r'jet: $2\alpha$', color='r', fontsize=8); ax[0].text(0.03, 6*al/5-0.017, r'plume: $6\alpha/5$', color='b', fontsize=8)
ax[0].set_ylim(0, 0.3); ax[0].set_xlabel(r'$z/l_M$'); ax[0].set_ylabel(r'$b/z$ (half-width/height)')
ax[1].loglog(z, Q, 'k-', label=r'$Q$ (numerical)'); ax[1].loglog(z, 2*al*np.sqrt(np.pi)*z, 'r--', lw=0.9, label=r'jet: $\propto z$')
ax[1].loglog(z[z > 3], np.pi*(6*al/5)*(9*al/(10*np.pi))**(1/3)*z[z > 3]**(5/3), 'b-.', lw=0.9, label=r'plume: $\propto z^{5/3}$')
ax[1].set_xlabel(r'$z/l_M$'); ax[1].set_ylabel(r'volume flux $Q/(M_0^{1/2}l_M)$'); ax[1].legend(loc='upper left')
fig.tight_layout(); save(fig, 'ch31_plume', params=dict(alpha=al, Q0=1e-2, M0=1, F0=1))
print('forced plume b/z at z=300', (b/z)[-1], 'at z=0.03', np.interp(0.03, z, b/z))
# ---- (2) plume in linear stratification
F0, N = 1.0, 1.0   # nondimensionalised by F^{1/4}N^{-3/4}
b0 = 6*al*1e-3/5; w0 = 5/(6*al)*(9*al*F0/(10*np.pi))**(1/3)*1e-3**(-1/3); yy = [np.pi*b0**2*w0, np.pi*b0**2*w0**2, F0]
ev = lambda z, y, N2: y[1]-1e-7; ev.terminal = True
s = solve_ivp(lambda z, y: plume(z, y, N**2), [1e-3, 50], yy, events=lambda z, y: ev(z, y, 1), rtol=1e-10, max_step=0.01)
zz, Q, M, F = s.t, *s.y
zn = zz[np.argmin(abs(F))]; print('zmax', zz[-1], 'z_neutral(F=0)', zn)
fig, ax = plt.subplots(figsize=(5.2, 3.3))
ax.plot(zz, F/F0, 'k-', label=r'buoyancy flux $F/F_0$'); ax.plot(zz, M/M.max(), 'r--', label=r'momentum flux $M/M_{\max}$'); ax.plot(zz, Q/Q.max(), 'b-.', label=r'volume flux $Q/Q_{\max}$')
ax.axvline(zn, color='gray', lw=0.6, ls=':'); ax.axvline(zz[-1], color='gray', lw=0.6, ls=':')
ax.text(zn-0.05, 0.55, 'neutral\nbuoyancy', ha='right', fontsize=8); ax.text(zz[-1]-0.05, 0.55, 'max. rise', ha='right', fontsize=8)
ax.set_xlabel(r'$z\,N^{3/4}/F_0^{1/4}$'); ax.set_ylabel('flux (normalised)'); ax.legend(loc='lower left'); ax.set_xlim(0, 4.6)
save(fig, 'ch31_plumestrat', params=dict(alpha=al))
# ---- (3) Grossmann-Lohse Nu(Ra)
c1, c2, c3, c4, a = 8.05, 1.38, 0.487, 0.0252, 0.922; Rec = (2*a)**2
f = lambda x: (1+x**4)**-0.25; g = lambda x: x*f(x)
def GL(Ra, Pr):
    def eq(v):
        Nu, Re = np.exp(v); gg = g(np.sqrt(Rec/Re))
        return [((Nu-1)*Ra*Pr**-2-(c1*Re**2/gg+c2*Re**3))/((Nu-1)*Ra*Pr**-2),
                ((Nu-1)-(c3*Re**.5*Pr**.5*f(2*a*Nu/np.sqrt(Rec)*gg)**.5+c4*Pr*Re*f(2*a*Nu*gg)))/(Nu-1)]
    sol, info, ier, _ = fsolve(eq, [np.log(0.05*Ra**.32), np.log(0.1*Ra**.5/Pr**.7)], full_output=True)
    assert ier == 1; return np.exp(sol[0])
Ras = np.logspace(5, 18, 66); res = {}
for Pr in [0.7, 4.38]: res[Pr] = np.array([GL(R, Pr) for R in Ras])
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
for (Pr, Nu), c, ls in zip(res.items(), 'kr', ['-', '--']):
    ax[0].loglog(Ras, Nu, color=c, ls=ls, label=r'GL model, $\mathrm{Pr}=%g$' % Pr); ax[1].loglog(Ras, Nu*Ras**(-1/3), color=c, ls=ls)
Nu07 = res[0.7]; i = np.argmin(abs(Ras-1e10))
ax[0].loglog(Ras, Nu07[i]*(Ras/Ras[i])**(1/3), 'b-.', lw=0.8, label=r'$\mathrm{Ra}^{1/3}$'); ax[0].loglog(Ras, Nu07[i]*(Ras/Ras[i])**0.5, 'g:', lw=0.9, label=r'$\mathrm{Ra}^{1/2}$')
ax[0].set_xlabel(r'$\mathrm{Ra}$'); ax[0].set_ylabel(r'$\mathrm{Nu}$'); ax[0].legend(loc='upper left')
ax[1].set_xlabel(r'$\mathrm{Ra}$'); ax[1].set_ylabel(r'compensated $\mathrm{Nu}\,\mathrm{Ra}^{-1/3}$')
fig.tight_layout(); save(fig, 'ch31_nura', params=dict(c=[c1, c2, c3, c4, a], note='Stevens et al. 2013 constants'))
beta = np.gradient(np.log(Nu07), np.log(Ras))
for R in [1e6, 1e8, 1e10, 1e12, 1e14, 1e16, 1e18]: print('Ra', R, 'Nu', np.interp(np.log(R), np.log(Ras), Nu07), 'local exp', np.interp(np.log(R), np.log(Ras), beta))
# ---- (4) MOST
kap = 0.4; ust = 0.3; z0 = 0.03; zs = np.logspace(-0.5, 2, 100)
def psim(zeta):
    if zeta >= 0: return -5*zeta
    x = (1-16*zeta)**0.25; return 2*np.log((1+x)/2)+np.log((1+x*x)/2)-2*np.arctan(x)+np.pi/2
def phim(zeta): return 1+5*zeta if zeta >= 0 else (1-16*zeta)**-0.25
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
for L, c, ls, lab in [(-20, 'r', '--', r'unstable $L=-20$ m'), (1e9, 'k', '-', 'neutral'), (100, 'b', '-.', r'stable $L=100$ m')]:
    U = ust/kap*np.array([np.log(zz_/z0)-psim(zz_/L) for zz_ in zs]); ax[0].semilogy(U, zs, color=c, ls=ls, label=lab)
    print('L', L, 'U(10m)', ust/kap*(np.log(10/z0)-psim(10/L)))
ax[0].set_xlabel(r'$U$ (m/s)'); ax[0].set_ylabel(r'height $z$ (m)'); ax[0].legend(loc='lower right', fontsize=8)
zeta = np.linspace(-2, 1, 300); ax[1].plot(zeta, [phim(q) for q in zeta], 'k-')
ax[1].axhline(1, color='gray', lw=0.5); ax[1].axvline(0, color='gray', lw=0.5); ax[1].set_xlabel(r'$\zeta=z/L$'); ax[1].set_ylabel(r'$\phi_m(\zeta)$'); ax[1].set_ylim(0, 7)
ax[1].text(-1.9, 0.3, 'unstable', fontsize=8); ax[1].text(0.35, 5.2, 'stable', fontsize=8)
fig.tight_layout(); save(fig, 'ch31_most', params=dict(ustar=ust, z0=z0, kappa=kap))
print('phi_m(-0.485)', phim(-10/20.6), 'L1', -ust**3*300/(kap*9.81*0.1))
# ---- (5) Gaussian plume ground-level concentration (Briggs open-country)
x = np.logspace(2, 4.7, 200); Qs, u, H = 1.0, 5.0, 50.0
cl = {'B': (lambda x: 0.16*x/np.sqrt(1+1e-4*x), lambda x: 0.12*x), 'D': (lambda x: 0.08*x/np.sqrt(1+1e-4*x), lambda x: 0.06*x/np.sqrt(1+1.5e-3*x)),
      'F': (lambda x: 0.04*x/np.sqrt(1+1e-4*x), lambda x: 0.016*x/(1+3e-4*x))}
fig, ax = plt.subplots(figsize=(5.2, 3.3))
for (k_, (sy, sz)), c, ls in zip(cl.items(), 'rkb', ['--', '-', '-.']):
    C = Qs/(np.pi*u*sy(x)*sz(x))*np.exp(-H**2/(2*sz(x)**2))*1e6; ax.loglog(x/1e3, C, color=c, ls=ls, label='class %s' % k_)
    j = np.argmax(C); print('class', k_, 'xmax(m)', x[j], 'Cmax ug/m3', C[j])
ax.set_xlabel(r'downwind distance $x$ (km)'); ax.set_ylabel(r'ground-level centreline $C$ ($\mu$g/m$^3$ per g/s)'); ax.set_ylim(1e-3, 1e2); ax.legend(loc='lower left')
save(fig, 'ch31_gplume', params=dict(Q=Qs, u=u, H=H, note='Briggs open-country sigma_y, sigma_z'))
# ---- (6) Borghi diagram
x = np.logspace(-1, 4, 100); fig, ax = plt.subplots(figsize=(5.2, 3.8))
ax.loglog(x, 1/x, 'k-'); ax.loglog(x, x**(1/3), 'r--'); ax.loglog(x, 100**(2/3)*x**(1/3), 'b-.'); ax.loglog(x, x, 'g:'); ax.loglog(x, 1+0*x, 'm-', lw=0.8)
ax.set_xlim(0.1, 1e4); ax.set_ylim(0.1, 1e3)
for xt, yt, t in [(0.12, 0.14, 'laminar\nflame'), (2, 0.25, 'wrinkled flamelets'), (3, 1.35, 'corrugated'), (150, 25, 'thin reaction zones'), (0.15, 150, 'broken reaction')]:
    ax.text(xt, yt, t, fontsize=8, ha='left')
ax.text(0.13, 5.5, r'$\mathrm{Re}_t=1$', rotation=-45, fontsize=8); ax.text(2500, 12, r'$\mathrm{Ka}=1$', color='r', fontsize=8)
ax.text(2500, 330, r'$\mathrm{Ka}=100$', color='b', fontsize=8); ax.text(8, 16, r'$\mathrm{Da}=1$', color='g', fontsize=8, rotation=45)
ax.plot(125, 10, 'ko', ms=5); ax.text(180, 8, 'example', fontsize=8)
ax.set_xlabel(r'$\ell/\delta_L$'); ax.set_ylabel(r"$u'/S_L$"); save(fig, 'ch31_borghi', params=dict(Ka100=100))
# ---- (7) Burke-Schumann + counterflow scalar dissipation
Zst = 1/(1+4/0.233); T0, Tad = 300., 2230.; Zg = np.linspace(0, 1, 501)
YF = np.where(Zg > Zst, (Zg-Zst)/(1-Zst), 0); YO = np.where(Zg < Zst, 0.233*(1-Zg/Zst), 0)
T = np.where(Zg < Zst, T0+(Tad-T0)*Zg/Zst, Tad-(Tad-T0)*(Zg-Zst)/(1-Zst))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0)); a1 = ax[0]
a1.plot(Zg, YF, 'r--', label=r'$Y_{\rm CH_4}$'); a1.plot(Zg, YO/0.233, 'b-.', label=r'$Y_{\rm O_2}/0.233$'); a1.set_xlabel(r'mixture fraction $Z$'); a1.set_ylabel('mass fraction (scaled)')
a2 = a1.twinx(); a2.plot(Zg, T, 'k-', label='$T$'); a2.set_ylabel(r'$T$ (K)'); a1.axvline(Zst, color='gray', lw=0.5, ls=':'); a1.text(Zst+0.02, 0.7, r'$Z_{st}=%.3f$' % Zst, fontsize=8)
a1.legend(loc='upper right', fontsize=8); a2.legend(loc='center right', fontsize=8)
Zl = np.linspace(1e-3, 1-1e-3, 500)
for a_s, c, ls in [(100, 'k', '-'), (1000, 'r', '--')]:
    chi = a_s/np.pi*np.exp(-2*erfcinv(2*Zl)**2); ax[1].plot(Zl, chi, color=c, ls=ls, label=r'$a_s=%d\ \mathrm{s^{-1}}$' % a_s); print('chi_st', a_s, a_s/np.pi*np.exp(-2*erfcinv(2*Zst)**2))
ax[1].axvline(Zst, color='gray', lw=0.5, ls=':'); ax[1].set_xlabel(r'$Z$'); ax[1].set_ylabel(r'$\chi(Z)$ (s$^{-1}$)'); ax[1].legend()
fig.tight_layout(); save(fig, 'ch31_bs', params=dict(Zst=Zst, Tad=Tad))
# ---- (8) ocean turbulence scales
eps = np.logspace(-11, -5, 100); nu = 1.4e-6; Nb = 5e-3
fig, ax = plt.subplots(figsize=(5.0, 3.2)); ax.loglog(eps, (nu**3/eps)**0.25, 'k-', label=r'Kolmogorov $\eta$'); ax.loglog(eps, (eps/Nb**3)**0.5, 'r--', label=r'Ozmidov $L_O=(\varepsilon/N^3)^{1/2}$')
ax.axvline(nu*Nb**2, color='gray', lw=0.6, ls=':'); ax.text(nu*Nb**2*1.3, 3e-4, r'$\mathrm{Re}_b=1$', fontsize=8)
ax.set_xlabel(r'dissipation rate $\varepsilon$ (W/kg)'); ax.set_ylabel('length (m)'); ax.legend(loc='upper left'); save(fig, 'ch31_ocean', params=dict(nu=nu, N=Nb))
print('Re_b', 1e-9/(nu*Nb**2), 'eta', (nu**3/1e-9)**.25, 'LO', (1e-9/Nb**3)**.5)
# ---- (9) convective boundary layer profiles
A = 0.2; zz = np.linspace(0, 1, 200)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 2.9))
ax[0].plot(1-(1+A)*zz, zz, 'k-'); ax[0].axvline(0, color='gray', lw=0.5); ax[0].axhline(1, color='gray', lw=0.5, ls=':')
ax[0].set_xlabel(r"$\overline{w'\theta'}/Q_H$"); ax[0].set_ylabel(r'$z/z_i$'); ax[0].text(-0.17, 0.9, 'entrainment', fontsize=8)
sw = np.sqrt(1.8*zz**(2/3))*(1-0.8*zz); ax[1].plot(sw, zz, 'k-'); ax[1].set_xlabel(r'$\sigma_w/w_*$'); ax[1].set_ylabel(r'$z/z_i$'); ax[1].set_ylim(0, 1.05)
print('sigma_w max', sw.max(), zz[np.argmax(sw)])
fig.tight_layout(); save(fig, 'ch31_cbl', params=dict(A=A, fit='Lenschow et al. 1980'))
