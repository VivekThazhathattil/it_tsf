import numpy as np, figstyle as fs
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq, minimize_scalar
plt = fs.plt
kap, Bc = 0.41, 5.0
# ---- A wall-position error with Spalding
def spalding_U(yp):   # invert y+ = U+ + exp(-kB)[e^{kU}-1-kU-(kU)^2/2-(kU)^3/6]
    f = lambda U, y: U+np.exp(-kap*Bc)*(np.exp(kap*U)-1-kap*U-(kap*U)**2/2-(kap*U)**3/6)-y
    return np.array([brentq(f, 0, 40, args=(y,)) for y in np.atleast_1d(yp)])
nu = 1e-6; ut = 0.05; Ue = 1.0
yt = np.logspace(np.log10(40), np.log10(400), 15)*nu/ut; Ut = ut*spalding_U(yt*ut/nu)
def fit_ut(y, U):
    r = lambda u: np.sum((U/u-np.log(y*u/nu)/kap-Bc)**2); return minimize_scalar(r, bounds=(0.02, 0.1), method='bounded', options=dict(xatol=1e-10)).x
def fit_ut3(y, U):   # also fit offset
    from scipy.optimize import least_squares
    s = least_squares(lambda p: U/p[0]-np.log((y+p[1])*p[0]/nu)/kap-Bc, [0.05, 0.0], x_scale=[0.05, 1e-4]); return s.x
print('log-law fit on exact data (no offset): u_tau =', fit_ut(yt, Ut), ' (true 0.05) -> bias from Spalding vs log law at 40<y+<400')
base = fit_ut(yt, Ut); dp = np.array([0, 1, 2, 5, 10, 20]); err = []; err3 = []
for d in dp:
    dl = d*nu/ut; e = fit_ut(yt+dl, Ut); err.append(100*(e/ut-1)); p3 = fit_ut3(yt+dl, Ut); err3.append(100*(p3[0]/ut-1))
    print('offset +%g wall units (%.3f mm): u_tau error %.2f%%, Cf error %.2f%%; 3-param fit gives u_tau error %.2f%%, recovered offset %.3f mm (true %.3f)' % (d, dl*1e3, err[-1], 2*err[-1], err3[-1], -p3[1]*1e3, -dl*1e3))
# linear sublayer slope method
ys = np.linspace(2, 6, 5)*nu/ut; Us = ut*spalding_U(ys*ut/nu); errl = []
for d in dp:
    yy = ys+d*nu/ut; slope = np.sum(yy*Us)/np.sum(yy*yy); u_est = np.sqrt(nu*slope); errl.append(100*(u_est/ut-1))   # U = (ut^2/nu) y => through origin
print('sublayer method u_tau error (%) vs offset', np.round(errl, 2))
fig, ax = plt.subplots(); ax.plot(dp, err, 'ko-', label='log-law fit, $40<y^+<400$'); ax.plot(dp, err3, 'bs:', label='log-law fit with offset as a third parameter'); ax.plot(dp, errl, 'r^--', label='sublayer slope, $2<y^+<6$')
ax.set_xlabel('wall-position error $\\Delta^+=\\Delta u_\\tau/\\nu$'); ax.set_ylabel('error in $u_\\tau$ (\\%)'); ax.legend(fontsize=8); fig.tight_layout(); fs.save(fig, 'ch11_more6_offset')
# ---- B atmospheric
z = np.logspace(0, np.log10(200), 100); u10 = 5.0
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.1))
for z0, st, lab in ((0.0002, 'k-', '$z_0=0.2$ mm'), (0.03, 'r--', '$z_0=3$ cm'), (0.5, 'b-.', '$z_0=0.5$ m')):
    us = kap*u10/np.log(10/z0); u = us/kap*np.log(z/z0); alpha = 1/np.log(10/z0); up = u10*(z/10)**alpha
    ax[0].plot(u, z, st, label=lab); m_ = z >= 10; ax[1].plot(100*(up/u-1)[m_], z[m_], st)
    print('z0', z0, 'u*', us, 'u(100)', us/kap*np.log(100/z0), 'alpha(10m)', alpha, 'power-law u(100)', u10*10**alpha, '1/7-law u(100)', u10*10**(1/7), 'cube ratio 1/7 vs log (100m)', (u10*10**(1/7)/(us/kap*np.log(100/z0)))**3)
ax[0].plot(u10*(z/10)**(1/7), z, 'g:', label='1/7 power law'); ax[0].set_xlim(0, 10); ax[0].set_xlabel('mean wind $U$ (m/s)'); ax[0].set_ylabel('height $z$ (m)'); ax[0].legend(fontsize=8)
ax[1].set_xlabel('power law (matched at 10 m) minus log law (\\%)'); ax[1].set_ylabel('height $z$ (m)'); ax[1].axvline(0, color='k', lw=0.5); fig.tight_layout(); fs.save(fig, 'ch11_more6_wind')
u1, u2, z1, z2 = 5.0, 6.2, 10.0, 40.0; lz0 = (u2*np.log(z1)-u1*np.log(z2))/(u2-u1); print('two-height: z0', np.exp(lz0), 'u*', kap*(u2-u1)/np.log(z2/z1))
# ---- C Blasius
def rhs(t, s): return [s[1], s[2], -0.5*s[0]*s[2]]
def shoot(s): sol = solve_ivp(rhs, [0, 12], [0, 0, s], rtol=1e-11, atol=1e-13); return sol.y[1, -1]-1
s0 = brentq(shoot, 0.2, 0.5); sol = solve_ivp(rhs, [0, 12], [0, 0, s0], rtol=1e-11, atol=1e-13, dense_output=True, max_step=0.01)
eta = np.linspace(0, 12, 2401); f, fp, fpp = sol.sol(eta); e99 = np.interp(0.99, fp, eta); dstar = eta[-1]-f[-1]; th = np.trapezoid(fp*(1-fp), eta)
print('f2(0)', s0, 'eta99', e99, 'delta*', dstar, 'theta', th, 'H', dstar/th, 'Cf*sqrt(Rex)', 2*s0/np.sqrt(2)*1, 'check 2*theta=Cf*x', 2*th)
# eta = y sqrt(U/(nu x)); tau_w = mu U sqrt(U/(nu x)) f''(0)/sqrt(2)? derived: with f'''+f f''/2=0 and eta=y sqrt(U/nu x): tau_w=mu U^{3/2} (nu x)^{-1/2} f''(0)
cf = 2*s0; print('Cf sqrt(Re_x)', cf)
d_cubic = np.sqrt(280/13); cf_cubic = 2*1.5/d_cubic; print('cubic: delta/sqrt(nu x/U)', d_cubic, 'Cf sqrt(Re)', cf_cubic, 'theta coefficient', 39/280*d_cubic)
rho = 1.2; Uu = 3.0; nuu = 1.5e-5; xx = 0.25; Rx = Uu*xx/nuu; print('Re_x', Rx, 'delta99 mm', 1e3*e99*np.sqrt(nuu*xx/Uu), 'tau_w Pa', 0.5*rho*Uu**2*cf/np.sqrt(Rx), 'delta* mm', 1e3*dstar*np.sqrt(nuu*xx/Uu))
# turbulent 1/7 power-law integral analysis
coef = (0.0225*(72/7)*(5/4))**(4/5); Cf_t = 2*0.0225*coef**(-0.25); print('1/7 law: delta/x coefficient', coef, 'Cf coefficient', Cf_t, 'mean CF coefficient', 1.25*Cf_t)
Rex = np.logspace(5, 8, 3); print('Cf turbulent', Cf_t*Rex**-0.2, 'Cf laminar', cf/np.sqrt(Rex))
# 1/7 H
n = 7; print('H(1/7)=', (n+2)/n)
fig, ax = plt.subplots(); ax.plot(fp, eta/e99, 'k-', label='Blasius (laminar)'); ax.plot(1.5*np.minimum(eta/e99, 1)-0.5*np.minimum(eta/e99, 1)**3, eta/e99, 'r--', label='cubic profile'); yy = np.linspace(0, 1, 200); ax.plot(yy**(1/7), yy, 'b-.', label='1/7 power law (turbulent)')
ax.set_ylim(0, 1.2); ax.set_xlim(0, 1.05); ax.set_xlabel('$U/U_e$'); ax.set_ylabel('$y/\\delta$'); ax.legend(loc='lower right', fontsize=8); fig.tight_layout(); fs.save(fig, 'ch11_more6_blasius')
# ---- D plate drag with transition
L = 6.0; Uw = 3.0; nuw = 1e-6; ReL = Uw*L/nuw; Rc = 5e5; A = 1.25*Cf_t*Rc**0.8-1.328*Rc**0.5
CFt = 1.25*Cf_t*ReL**-0.2; CFm = CFt-A/ReL; CFl = 1.328/np.sqrt(ReL)
print('ReL', ReL, 'CF turb', CFt, 'CF mixed', CFm, 'CF lam', CFl, 'A', A, 'xc', Rc*nuw/Uw, 'xc/L', Rc*nuw/Uw/L)
S = 6*0.6; q = 0.5*1000*Uw**2*S; print('Drag N: turbulent', q*CFt, 'mixed', q*CFm, 'diff %', 100*(CFt/CFm-1))
ReG = np.logspace(5, 9, 100); fig, ax = plt.subplots(); ax.loglog(ReG, 1.328/np.sqrt(ReG), 'b-.', label='laminar $1.328\\,\\mathrm{Re}_L^{-1/2}$'); ax.loglog(ReG, 1.25*Cf_t*ReG**-0.2, 'r--', label='turbulent from leading edge'); mm_ = ReG >= Rc; ax.loglog(ReG[mm_], (1.25*Cf_t*ReG**-0.2-A/ReG)[mm_], 'k-', label='laminar start, $\\mathrm{Re}_c=5\\times10^5$')
ax.plot([ReL], [CFm], 'ko'); ax.set_xlabel('$\\mathrm{Re}_L=UL/\\nu$'); ax.set_ylabel('mean friction coefficient $C_F$'); ax.legend(fontsize=8); fig.tight_layout(); fs.save(fig, 'ch11_more6_plate')
# ---- IV1 law of the wall
yp = np.logspace(-1, 3.5, 300); Up = spalding_U(yp); dU = np.gradient(Up, yp); nut = 1/dU-1
for y0 in (1, 5, 10, 30, 100, 300): k = np.argmin(abs(yp-y0)); print('y+', y0, 'U+', Up[k], 'log', np.log(y0)/kap+Bc, 'nut/nu', nut[k], 'kappa y+', kap*y0, 'Reynolds share of stress', nut[k]/(1+nut[k]))
print('Re_tau 1000: log layer 30..0.15*1000 =150 y+; fraction of delta', 150/1000)
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.1)); ax[0].semilogx(yp, Up, 'k-', label='Spalding composite'); ax[0].semilogx(yp[yp < 12], yp[yp < 12], 'r--', label='$U^+=y^+$'); ax[0].semilogx(yp[yp > 12], np.log(yp[yp > 12])/kap+Bc, 'b-.', label='$\\kappa^{-1}\\ln y^++B$'); ax[0].set_ylim(0, 25); ax[0].set_xlabel('$y^+$'); ax[0].set_ylabel('$U^+$'); ax[0].legend(fontsize=8)
ax[1].loglog(yp, nut, 'k-', label='$\\nu_t/\\nu$ implied by the composite'); ax[1].loglog(yp[yp > 20], kap*yp[yp > 20], 'b-.', label='$\\kappa y^+$'); ax[1].set_ylim(1e-2, 1e3); ax[1].set_xlabel('$y^+$'); ax[1].set_ylabel('$\\nu_t/\\nu$'); ax[1].legend(fontsize=8, loc='upper left'); fig.tight_layout(); fs.save(fig, 'ch11_more6_law')
# ---- IV2 separation resistance
for yd in (0.02, 0.05, 0.1, 0.2): print('y/delta', yd, 'laminar U/Ue', np.interp(yd*e99, eta, fp), 'turbulent 1/7', yd**(1/7))
Re_x = 1e6; print('Cf at Re_x=1e6: lam', cf/np.sqrt(Re_x), 'turb', Cf_t*Re_x**-0.2, 'ratio', Cf_t*Re_x**-0.2/(cf/np.sqrt(Re_x)))
# momentum flux in lower 20% of delta, relative
mfl = np.trapezoid((fp**2)[eta <= 0.2*e99], eta[eta <= 0.2*e99])/ (0.2*e99); mft = quad(lambda y: y**(2/7), 0, 0.2)[0]/0.2; print('mean u^2/Ue^2 in lower 20%: lam', mfl, 'turb', mft)
# Falkner-Skan separation: find beta with f''(0)=0
def fs_rhs(t, s, b): return [s[1], s[2], -s[0]*s[2]-b*(1-s[1]**2)]
def fb(b): sol = solve_ivp(fs_rhs, [0, 14], [0, 0, 0.0], args=(b,), rtol=1e-11, atol=1e-13); return sol.y[1, -1]-1
bs_ = brentq(fb, -0.25, -0.15); m = bs_/(2-bs_); print('beta_sep', bs_, 'm', m, 'U ratio after x doubles', 2**m, 'Cp rise', 1-2**(2*m), 'x ratio 10:', 1-10**(2*m))
