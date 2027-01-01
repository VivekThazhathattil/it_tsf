"""Extra explanatory figures for chapter 15 (LES numerics, inflow, walls). Run from anywhere."""
from figstyle import *
rng = np.random.default_rng(1)
kap = 0.41
# 1 derivative of a sampled sine at 25, 8, 4 points per wavelength (2nd-order central)
fig, ax = plt.subplots(1, 3, figsize=(6.8, 2.3), sharey=True)
for a, P in zip(ax, (25, 8, 4)):
    th = 2*np.pi/P; xs = np.arange(0, 2*P+1)*th; xf = np.linspace(0, 4*np.pi, 400)
    a.plot(xf, np.cos(xf), 'k', label='exact $f_x/k$')
    a.plot(xs, np.sin(th)/th*np.cos(xs), 'ro', ms=3.2, label='scheme at grid points')
    a.set(xlabel=r'$kx$', xlim=(0, 4*np.pi)); a.text(0.4, -1.45, r'%d pts/$\lambda$: ratio %.2f' % (P, np.sin(th)/th), fontsize=7.5)
ax[0].set_ylabel(r'$f_x/k$'); ax[0].set_ylim(-1.6, 1.9); ax[0].legend(fontsize=6.5, loc='upper left', ncol=1)
fig.tight_layout(); save(fig, 'ch15_ppw_waves', params={'ppw': [25, 8, 4]})
# 2 advection of a narrow pulse with 2nd/4th central and 6th Pade
N = 100; h = 1/N; x = np.arange(N)*h; I = np.eye(N)
def sh(j): return np.roll(I, j, axis=1)
D2 = (sh(1)-sh(-1))/(2*h); D4 = (8*(sh(1)-sh(-1))-(sh(2)-sh(-2)))/(12*h)
A = I+np.roll(I, 1, 1)/3+np.roll(I, -1, 1)/3; B = 14/9*(sh(1)-sh(-1))/(2*h)+1/9*(sh(2)-sh(-2))/(4*h); P6 = np.linalg.solve(A, B)
def pulse(x0): d = (x-x0+.5) % 1-.5; return np.exp(-(d/(3*h))**2)
u0 = pulse(0.2); T = 0.5; dt = 0.2*h; ns = int(round(T/dt)); res = {}
for n, D in (('2nd central', D2), ('4th central', D4), ('6th Pade', P6)):
    u = u0.copy(); M = -D
    for _ in range(ns):
        k1 = M@u; k2 = M@(u+dt/2*k1); k3 = M@(u+dt/2*k2); k4 = M@(u+dt*k3); u = u+dt/6*(k1+2*k2+2*k3+k4)
    res[n] = u
fig, ax = plt.subplots(figsize=(6.6, 2.6)); ax.plot(x, pulse(0.7), 'k', label='exact')
for (n, u), c, l in zip(res.items(), 'rbg', ('--', '-.', ':')): ax.plot(x, u, c, ls=l, label=n)
ax.set(xlabel=r'$x/L$', ylabel=r'$u$', xlim=(0.35, 0.85)); ax.legend(fontsize=7)
fig.tight_layout(); save(fig, 'ch15_pulse_dispersion', params={'N': N, 'pulse sigma/h': 3, 'distance/L': T})
print('pulse max err', {n: float(abs(u-pulse(0.7)).max()) for n, u in res.items()})
# 3 filter transfer functions and the band between k_c and k_max
q = np.linspace(0, 1, 300)
fig, ax = plt.subplots(figsize=(5.2, 3.0))
ax.axvspan(0.5, 1, color='0.88'); ax.plot(q, np.exp(-(np.pi*q)**2/24), 'r--', label=r'implicit: $\Delta=h$'); ax.plot(q, np.exp(-(np.pi*q*2)**2/24), 'b-', label=r'explicit: $\Delta=2h$')
ax.axvline(0.5, color='k', lw=0.7, ls=':'); ax.text(0.52, 0.9, r'band $k_c<k<k_{max}$', fontsize=8); ax.text(0.47, 0.03, r'$k_c=\pi/2h$', fontsize=8, ha='right')
ax.set(xlabel=r'$k/k_{max}=kh/\pi$', ylabel=r'$\hat G(k)$ (Gaussian filter)', xlim=(0, 1), ylim=(0, 1.02)); ax.legend(fontsize=8, loc='lower left')
fig.tight_layout(); save(fig, 'ch15_filter_band')
print('G(kmax):', np.exp(-np.pi**2/24), np.exp(-np.pi**2/6))
# 4 Kolmogorov scale vs wall distance in the log layer
yp = np.logspace(np.log10(30), np.log10(5000), 100)
fig, ax = plt.subplots(figsize=(5.2, 3.2))
ax.loglog(yp, yp, 'k', label=r'$y^+$ (energetic eddy size)'); ax.loglog(yp, kap*yp, 'b--', label=r'$L_S^+=\kappa y^+$ (shear scale)'); ax.loglog(yp, (kap*yp)**.25, 'r-.', label=r'$\eta^+=(\kappa y^+)^{1/4}$')
ax.set(xlabel=r'$y^+$', ylabel='length in wall units'); ax.legend(fontsize=8, loc='upper left')
fig.tight_layout(); save(fig, 'ch15_eta_wall')
print('eta+', [(y, round((kap*y)**.25, 2)) for y in (30, 100, 1000)], 'LS/eta@100', (kap*100)**.75)
# 5 wall-normal grid: uniform vs geometric stretching
r = 1.05; dp = 2630; j = np.arange(0, 200); yst = (r**j-1)/(r-1); Nst = np.log(1+dp*(r-1))/np.log(r)
fig, ax = plt.subplots(1, 2, figsize=(6.8, 2.8))
ax[0].semilogy(j, yst, 'r', label=r'stretched, ratio 1.05'); ax[0].semilogy(j, j, 'k--', label=r'uniform, $\Delta y^+=1$'); ax[0].axhline(dp, color='gray', lw=0.7)
ax[0].set(xlabel='wall-normal cell index $j$', ylabel=r'$y^+_j$', xlim=(0, 200), ylim=(1, 1e4)); ax[0].legend(fontsize=7, loc='lower right'); ax[0].text(3, 3300, r'$\delta^+=2630$', fontsize=8)
ax[1].loglog(yst[1:], r**(j[:-1]), 'r', label='stretched'); ax[1].loglog([1, 1e4], [1, 1], 'k--', label='uniform')
ax[1].set(xlabel=r'$y^+$', ylabel=r'cell height $\Delta y^+$', xlim=(1, 1e4), ylim=(0.5, 1e3)); ax[1].legend(fontsize=7, loc='upper left')
fig.tight_layout(); save(fig, 'ch15_wall_grid', params={'r': r, 'delta+': dp}); print('N stretched', Nst)
# 6 statistical convergence of a running mean
dtt = 0.05; TI = 1.0; nn = 100000; a = np.exp(-dtt/TI); fig, ax = plt.subplots(figsize=(5.4, 3.2))
t = (np.arange(nn)+1)*dtt
for c in 'rbcmg':
    xx = np.empty(nn); xx[0] = rng.standard_normal()
    z = rng.standard_normal(nn)*np.sqrt(1-a*a)
    for i in range(1, nn): xx[i] = a*xx[i-1]+z[i]
    ax.semilogx(t[::20], (np.cumsum(xx)/np.arange(1, nn+1))[::20], c, lw=0.8)
ax.semilogx(t[::20], np.sqrt(2*TI/t[::20]), 'k--'); ax.semilogx(t[::20], -np.sqrt(2*TI/t[::20]), 'k--')
ax.set(xlabel=r'averaging time $T/T_I$', ylabel=r'running mean / $\sigma$', xlim=(0.05, 5000), ylim=(-1.5, 1.5))
fig.tight_layout(); save(fig, 'ch15_stat_conv', params={'TI': TI, 'runs': 5})
# 7 channel stress budget (van Driest mixing-length model, Re_tau=550)
Ret = 550; y = np.linspace(0.05, Ret, 4000); l = kap*y*(1-np.exp(-y/26)); tau = 1-y/Ret
G = (-1+np.sqrt(1+4*l**2*tau))/(2*l**2); Rs = tau-G
ic = np.argmax(Rs > G); fig, ax = plt.subplots(figsize=(5.4, 3.2))
ax.semilogx(y, tau, 'k', label=r'total $1-y/h$'); ax.semilogx(y, G, 'r--', label=r'viscous $\mathrm{d}U^+/\mathrm{d}y^+$'); ax.semilogx(y, Rs, 'b-.', label=r'Reynolds $-\overline{u^\prime v^\prime}^+$')
ax.set(xlabel=r'$y^+$', ylabel='stress / $u_\\tau^2$', xlim=(0.5, 550), ylim=(0, 1.05)); ax.legend(fontsize=8, loc='center left')
fig.tight_layout(); save(fig, 'ch15_stress_budget', params={'Re_tau': Ret, 'model': 'van Driest mixing length, A+=26'}); print('crossover y+', y[ic])
# 8 near-wall streak and grids for DNS and LES
X, Z = np.meshgrid(np.linspace(0, 1000, 300), np.linspace(-100, 100, 120)); U = np.cos(2*np.pi*Z/100)*np.exp(-((X-500)/250)**2)
fig, ax = plt.subplots(1, 2, figsize=(6.8, 2.7), sharey=True)
for a_, (dx, dz, t_) in zip(ax, ((10, 5, 'DNS'), (75, 20, 'wall-resolved LES'))):
    a_.contourf(X, Z, U, levels=np.linspace(-1, 1, 9), cmap='RdBu_r', alpha=0.5)
    gx, gz = np.meshgrid(np.arange(0, 1001, dx), np.arange(-100, 101, dz)); a_.plot(gx, gz, 'k.', ms=1.5 if dx == 10 else 3)
    a_.set(xlabel=r'$x^+$', xlim=(0, 1000), ylim=(-100, 100)); a_.text(15, 82, r'%s: $\Delta x^+=%d,\ \Delta z^+=%d$' % (t_, dx, dz), fontsize=8, bbox=dict(fc='w', ec='none', pad=1))
ax[0].set_ylabel(r'$z^+$'); fig.tight_layout(); save(fig, 'ch15_streak_grids', params={'lambda_z+': 100, 'lambda_x+': 1000})
# 9 grid-point scaling with Reynolds number (Choi-Moin exponents, normalised at 1e5)
Re = np.logspace(5, 9, 50); fig, ax = plt.subplots(figsize=(5.2, 3.2))
for ex, c, l, n in ((37/14, 'k', '-', r'DNS, $\mathrm{Re}^{37/14}$'), (13/7, 'r', '--', r'wall-resolved LES, $\mathrm{Re}^{13/7}$'), (1, 'b', '-.', r'wall-modelled LES, $\mathrm{Re}^{1}$')):
    ax.loglog(Re, (Re/1e5)**ex, c, ls=l, label=n)
ax.set(xlabel=r'$\mathrm{Re}_{L_x}$', ylabel=r'$N/N(\mathrm{Re}=10^5)$'); ax.legend(fontsize=8, loc='upper left')
fig.tight_layout(); save(fig, 'ch15_cost_scaling'); print('ratio at 1e9', 1e4**(37/14), 1e4**(13/7), 1e4)
# 10 Cholesky: independent unit-variance field to a prescribed Reynolds-stress tensor
M_ = 4000; phi = rng.standard_normal((2, M_)); a_ = np.array([[2, 0], [-0.5, np.sqrt(0.75)]]); u = a_@phi
fig, ax = plt.subplots(1, 2, figsize=(6.4, 3.0))
ax[0].plot(phi[0], phi[1], 'k.', ms=1.5); ax[0].set(xlabel=r'$\phi_1$', ylabel=r'$\phi_2$', xlim=(-8, 8), ylim=(-5, 5)); ax[0].set_aspect('equal')
ax[1].plot(u[0], u[1], 'r.', ms=1.5); ax[1].set(xlabel=r'$u^\prime/u_\tau$', ylabel=r'$v^\prime/u_\tau$', xlim=(-8, 8), ylim=(-5, 5)); ax[1].set_aspect('equal')
fig.tight_layout(); save(fig, 'ch15_cholesky', params={'R11': 4, 'R22': 1, 'R12': -1}); print('sample cov', np.cov(u))
# 11 viscous decay distance of inflow disturbances vs wavelength
lam = np.logspace(-3.5, -0.5, 100); xv = 20*lam**2/(4*np.pi**2*1.5e-5); fig, ax = plt.subplots(figsize=(5.0, 3.1))
ax.loglog(lam*1e3, xv, 'k'); ax.plot([2, 10, 50], [20*l**2/(4*np.pi**2*1.5e-5) for l in (2e-3, 1e-2, 5e-2)], 'ro')
ax.set(xlabel=r'wavelength $\lambda$ (mm)', ylabel=r'e-folding distance $x_\nu$ (m)'); fig.tight_layout(); save(fig, 'ch15_decay_length', params={'U': 20, 'nu': 1.5e-5})
print('xnu', [20*l**2/(4*np.pi**2*1.5e-5) for l in (2e-3, 1e-2, 5e-2)])
# 12 decay of homogeneous turbulence behind a grid
xm = np.linspace(40, 120, 100); fig, ax = plt.subplots(figsize=(5.0, 3.1))
for n, c, l in ((1.2, 'r', '--'), (1.25, 'k', '-'), (1.3, 'b', '-.')): ax.plot(xm, (xm/40)**-n, c, ls=l, label=r'$n=%.2f$' % n)
ax.set(xlabel=r'$x/M$', ylabel=r'$\overline{u^{\prime2}}$ relative to its value at $x/M=40$', ylim=(0, 1.02)); ax.legend(fontsize=8)
fig.tight_layout(); save(fig, 'ch15_hit_decay'); print('decay 40->98', (98/40)**-1.25)
# 13 halo fraction
n = np.arange(16, 129); fig, ax = plt.subplots(figsize=(5.0, 3.1))
for s, c, l in ((1, 'k', '-'), (2, 'r', '--'), (3, 'b', '-.')): ax.plot(n, 100*(((n+2*s)/n)**3-1), c, ls=l, label=r'$s=%d$' % s)
ax.set(xlabel=r'cells per rank edge $n$', ylabel='halo cells / interior cells (%)'); ax.legend(fontsize=8)
fig.tight_layout(); save(fig, 'ch15_halo_frac'); print('halo n=64', [100*(((64+2*s)/64)**3-1) for s in (1, 3)])
