"""Chapter 31 figures (scalars): scale ratios, model scalar spectra, Taylor dispersion (random walk), Taylor 1921, jet profiles, beta PDF."""
from figstyle import *
from scipy.stats import beta as betad
rng = np.random.default_rng(3101)
# ---- (1) scalar length scales relative to Kolmogorov scale vs Sc
Sc = np.logspace(-3, 4, 200)
ratio = np.where(Sc >= 1, Sc**-0.5, Sc**-0.75)
fig, ax = plt.subplots(figsize=(5.2, 3.3))
ax.loglog(Sc, ratio, 'k-')
ax.loglog(Sc, Sc**-0.5, 'r--', lw=0.9); ax.loglog(Sc, Sc**-0.75, 'b-.', lw=0.9)
ax.set_ylim(2e-3, 30); ax.axhline(1, color='gray', lw=0.5)
for s, n, dy in [(0.025, 'Hg', 1.7), (0.71, 'air', 2.2), (7, 'water, heat', 0.4), (700, 'salt in water', 0.45), (2300, 'dye in water', 1.7)]:
    y = s**-0.5 if s >= 1 else s**-0.75
    ax.plot(s, y, 'ko', ms=4); ax.text(s, y*dy, n, ha='center', fontsize=8)
ax.text(2e-3, 0.012, r'$\eta_{OC}/\eta=\mathrm{Sc}^{-3/4}$', color='b', fontsize=8); ax.text(30, 0.4, r'$\eta_B/\eta=\mathrm{Sc}^{-1/2}$', color='r', fontsize=8)
ax.set_xlabel(r'Schmidt (or Prandtl) number $\mathrm{Sc}$'); ax.set_ylabel(r'$\eta_{s}/\eta$ (scalar / Kolmogorov scale)')
save(fig, 'ch31_scales', params=dict(note='eta_B/eta=Sc^-1/2 (Sc>1), eta_OC/eta=Sc^-3/4 (Sc<1)'))
# ---- (2) model scalar spectra (schematic, assembled from the asymptotic laws)
k = np.logspace(-3, 1.8, 600)   # k*eta
k0 = 2e-3
def spec(Sc):
    if Sc > 1:
        kB = 0.5*np.sqrt(Sc); base = np.where(k < 1, k**(-5/3), 1/k)
        E = base*(1+k/kB)*np.exp(-k/kB)
    elif Sc == 1: E = k**(-5/3)*np.exp(-2.5*k**(4/3))
    else:
        k1 = 0.8*Sc**0.75; E = k**(-5/3)*(1+(k/k1)**4)**-1*np.exp(-1.5*np.maximum(k-1, 0))
    return E/np.interp(k0, k, E)*k0**(-5/3)
fig, ax = plt.subplots(figsize=(5.4, 3.5))
for Sc_, c, ls in [(1000, 'k', '-'), (1, 'r', '--'), (0.01, 'b', '-.')]:
    ax.loglog(k, spec(Sc_), color=c, ls=ls, label=r'$\mathrm{Sc}=%g$' % Sc_)
kk = np.array([2e-3, 3e-2]); ax.loglog(kk, 2.0*kk**(-5/3), 'g:', lw=1); ax.text(2.5e-3, 1.2e5, r'$k^{-5/3}$', color='g')
kk = np.array([2, 12]); ax.loglog(kk, 1.6*kk**-1.0, 'm:', lw=1); ax.text(3, 1.2, r'$k^{-1}$', color='m')
e1 = np.interp(0.08, k, spec(0.01)); kk = np.array([0.08, 0.5]); ax.loglog(kk, 8*e1*(kk/0.08)**(-17/3), 'c:', lw=1); ax.text(0.2, 2e1, r'$k^{-17/3}$', color='c')
ax.set_ylim(1e-6, 1e8); ax.set_xlim(1e-3, 100)
ax.set_xlabel(r'wavenumber $k\eta$'); ax.set_ylabel(r'$E_\theta(k)$ (arb. units)'); ax.legend(loc='lower left')
save(fig, 'ch31_spectra', params=dict(note='schematic model spectra built from -5/3, -1, -17/3 laws with cut-offs; not data'))
# ---- (3) Taylor dispersion by random walk in Poiseuille pipe flow
Pe = 20.0; D = 1/Pe; N = 20000; dt = 2e-3; T = 12.0
y = rng.uniform(-1, 1, (2, N)); y = y[:, (y**2).sum(0) < 1]
while y.shape[1] < N:
    z = rng.uniform(-1, 1, (2, N)); y = np.concatenate([y, z[:, (z**2).sum(0) < 1]], 1)
y = y[:, :N]; xx = np.zeros(N); ts = []; var = []; nst = int(T/dt)
for i in range(nst):
    r2 = (y**2).sum(0); xx += 2*(1-r2)*dt + np.sqrt(2*D*dt)*rng.standard_normal(N)
    y += np.sqrt(2*D*dt)*rng.standard_normal((2, N))
    r = np.sqrt((y**2).sum(0)); out = r > 1; y[:, out] *= (2-r[out])/r[out]
    if i % 25 == 0: ts.append((i+1)*dt); var.append(xx.var())
ts = np.array(ts); var = np.array(var); Deff = D*(1+Pe**2/48)
print('MC slope late', np.polyfit(ts[ts > 6], var[ts > 6], 1)[0]/2, 'theory Deff', Deff, 'D', D)
Pes = np.logspace(-1, 4, 100)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 2.9))
ax[0].plot(ts, var, 'k-', label='random walk')
ax[0].plot(ts, 2*D*ts, 'b-.', label=r'$2Dt$ (molecular only)')
ax[0].plot(ts, 2*Deff*ts, 'r--', label=r'$2D_{\rm eff}t$ (Taylor)')
ax[0].set_xlabel(r'$tU/a$'); ax[0].set_ylabel(r'streamwise variance $\sigma_x^2/a^2$'); ax[0].legend(loc='upper left')
ax[1].loglog(Pes, 1+Pes**2/48, 'k-', label=r'$1+\mathrm{Pe}^2/48$'); ax[1].loglog(Pes, 1+0*Pes, 'b--', lw=0.8); ax[1].loglog(Pes, Pes**2/48, 'r:', label=r'$\mathrm{Pe}^2/48$')
ax[1].plot(Pe, 1+Pe**2/48, 'ro'); ax[1].set_xlabel(r'$\mathrm{Pe}=Ua/D$'); ax[1].set_ylabel(r'$D_{\rm eff}/D$'); ax[1].legend(loc='upper left')
fig.tight_layout(); save(fig, 'ch31_taylor', params=dict(Pe=Pe, N=N, dt=dt, T=T))
# ---- (4) Taylor 1921 single-particle dispersion
t = np.logspace(-2, 2, 200); TL = 1.0
fig, ax = plt.subplots(figsize=(5.0, 3.2))
msd = 2*TL**2*(t/TL-1+np.exp(-t/TL))
ax.loglog(t/TL, msd, 'k-', label=r'exact, $R_L=\mathrm{e}^{-\tau/T_L}$')
ax.loglog(t/TL, t**2, 'r--', label=r"ballistic $(u't)^2$"); ax.loglog(t/TL, 2*t*TL, 'b-.', label=r"diffusive $2u'^2T_Lt$")
ax.set_xlabel(r'$t/T_L$'); ax.set_ylabel(r"$\langle X^2\rangle/(u'T_L)^2$"); ax.legend(loc='upper left'); ax.set_ylim(1e-4, 1e4)
save(fig, 'ch31_lagr', params=dict(model='exponential Lagrangian autocorrelation'))
# ---- (5) round-jet mean profiles with constant eddy diffusivity (Landau-Schlichting similarity)
xi = np.linspace(0, 10, 400); h = 1+xi**2/4
fig, ax = plt.subplots(figsize=(5.0, 3.2))
xh = 2*np.sqrt(2**0.5-1)
ax.plot(xi/xh, h**-2, 'k-', label=r'velocity $U/U_c$')
for P, c, ls in [(1.0, 'r', '--'), (0.7, 'b', '-.')]: ax.plot(xi/xh, h**(-2*P), color=c, ls=ls, label=r'scalar, $\mathrm{Pr}_t=%.1f$' % P)
ax.plot(xi/xh, np.exp(-np.log(2)*(xi/xh)**2), 'g:', label='Gaussian')
ax.set_xlabel(r'$r/r_{1/2,U}$'); ax.set_ylabel(r'$U/U_c,\ \Theta/\Theta_c$'); ax.legend(); ax.set_xlim(0, 4)
for P in [1.0, 0.7]: print('width ratio', P, np.sqrt((2**(1/(2*P))-1)/(2**0.5-1)))
save(fig, 'ch31_jetprof', params=dict(Prt=[1.0, 0.7]))
# ---- (6) beta PDFs
Z = np.linspace(1e-3, 1-1e-3, 500); zm = 0.3
fig, ax = plt.subplots(figsize=(5.0, 3.2))
for g, c, ls in [(0.6, 'k', '-'), (0.2, 'r', '--'), (0.05, 'b', '-.'), (0.01, 'm', ':')]:
    a_ = zm*(1/g-1); b_ = (1-zm)*(1/g-1); ax.plot(Z, betad.pdf(Z, a_, b_), color=c, ls=ls, label=r'$g=%.2f$ ($\sigma_Z=%.2f$)' % (g, np.sqrt(g*zm*(1-zm))))
ax.set_ylim(0, 12); ax.set_xlabel(r'mixture fraction $Z$'); ax.set_ylabel(r'PDF $P(Z)$'); ax.legend(); save(fig, 'ch31_beta', params=dict(Zmean=zm))
# ---- (7) scalar variance in a strained blob: stirring alone does not mix
gam = 1.0; fig, ax = plt.subplots(1, 2, figsize=(7.4, 2.9)); t = np.linspace(0, 40, 2000)
for Pe_, c, ls in [(1e3, 'k', '-'), (1e5, 'r', '--'), (1e7, 'b', '-.')]:
    s0 = 1.0; Dd = gam*s0**2/Pe_; sB2 = Dd/gam
    s2 = sB2+(s0**2-sB2)*np.exp(-2*gam*t); V = s0*np.exp(-gam*t)/np.sqrt(s2)
    ax[0].semilogy(t, V, color=c, ls=ls, label=r'$\mathrm{Pe}=10^{%d}$' % round(np.log10(Pe_))); ax[1].semilogy(t, np.sqrt(s2), color=c, ls=ls)
    print('Pe', Pe_, 't*=0.5 ln Pe/gam', 0.5*np.log(Pe_))
ax[0].set_ylim(1e-12, 3); ax[0].set_xlim(0, 25); ax[0].set_xlabel(r'$\gamma t$'); ax[0].set_ylabel(r'blob variance $V/V_0$'); ax[0].legend(loc='lower left')
ax[1].set_xlim(0, 25); ax[1].set_xlabel(r'$\gamma t$'); ax[1].set_ylabel(r'layer thickness $\sigma/\sigma_0$'); ax[1].set_ylim(1e-4, 1.5)
fig.tight_layout(); save(fig, 'ch31_strain', params=dict(gamma=gam, model='1D Gaussian layer in compressive strain'))
