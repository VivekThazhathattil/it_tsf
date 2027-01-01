from figstyle import *
from scipy.optimize import brentq
from scipy.integrate import solve_ivp, trapezoid
def prandtl(Re, a=2.0, c=0.8): return brentq(lambda f: 1/np.sqrt(f)-a*np.log10(np.sqrt(f)*Re)+c, 1e-4, 0.1)
def loglaw(Re, kap, B):  # sqrt(8/f) = ln(Re sqrt(f)/(2 sqrt8))/kap + B - 3/(2kap)
    return brentq(lambda f: np.sqrt(8/f)-(np.log(Re*np.sqrt(f)/(2*np.sqrt(8)))/kap+B-1.5/kap), 1e-4, 0.1)
Re = np.logspace(3.3, 7, 60)
fig, ax = plt.subplots(figsize=(5.4, 3.4))
Rl = np.logspace(3, 3.4, 5); ax.loglog(Rl, 64/Rl, 'k:', label=r'laminar $64/Re$')
ax.loglog(Re, [prandtl(r) for r in Re], 'r-', label=r"Prandtl: $1/\sqrt{f}=2\log_{10}(Re\sqrt{f})-0.8$")
ax.loglog(Re[Re < 2e5], 0.3164*Re[Re < 2e5]**-0.25, 'b--', label=r'Blasius $0.3164\,Re^{-1/4}$')
ax.loglog(Re, [loglaw(r, 0.436, 6.13) for r in Re], 'c-.', label=r'log-law, $\kappa=0.436,B=6.13$')
ax.loglog(Re, [loglaw(r, 0.41, 5.2) for r in Re], 'm:', label=r'log-law, $\kappa=0.41,B=5.2$')
ax.set(xlabel=r'$Re_D=\bar U D/\nu$', ylabel=r'Darcy friction factor $f$', xlim=(1e3, 1e7), ylim=(0.007, 0.07)); ax.legend(fontsize=7.5, loc='upper right')
fig.tight_layout(); save(fig, 'ch11_friction', params=dict(note='smooth pipe, all curves computed; no wake correction'))
for r in [1e4, 1e5, 1e6]: print(r, prandtl(r), loglaw(r, .436, 6.13), loglaw(r, .41, 5.2), 0.3164*r**-.25)
# layer map
fig, ax = plt.subplots(figsize=(5.2, 3.3)); Rt = np.logspace(1.5, 4.5, 100)
ax.loglog(Rt, 5/Rt, 'k-', label=r'$y^+=5$'); ax.loglog(Rt, 30/Rt, 'b--', label=r'$y^+=30$'); ax.loglog(Rt, 0.15+0*Rt, 'r-.', label=r'$y/\delta=0.15$')
ax.fill_between(Rt, 30/Rt, np.maximum(0.15, 30/Rt), where=30/Rt < 0.15, color='c', alpha=0.2); ax.text(1500, 0.01, 'logarithmic layer', fontsize=8)
ax.text(40, 0.014, 'viscous+\nbuffer', fontsize=8); ax.text(200, 0.5, 'outer region', fontsize=8)
ax.set(xlabel=r'$Re_\tau$', ylabel=r'$y/\delta$', xlim=(30, 3e4), ylim=(1e-4, 1)); ax.legend(loc='lower left', fontsize=8)
fig.tight_layout(); save(fig, 'ch11_layer_map', params=dict(note='log layer between y+=30 and y/delta=0.15 exists only for Re_tau > 200'))
# Re_tau vs Re_b (Dean)
Rb = np.logspace(3.5, 6.5, 100); Cf = 0.073*Rb**-0.25; Rtau = Rb/2*np.sqrt(Cf/2)
fig, ax = plt.subplots(1, 2, figsize=(6.6, 3.1))
ax[0].loglog(Rb, Rtau, 'r-', label='Dean correlation'); ax[0].plot([5600, 13750], [180, 395], 'ko', label='channel DNS'); ax[0].set(xlabel=r'$Re_b=2\delta U_b/\nu$', ylabel=r'$Re_\tau$', xlim=(3e3, 3e6), ylim=(100, 3e4)); ax[0].legend(fontsize=8)
ax[1].loglog(Rtau, 1/Rtau, 'k-', label=r'$\delta_\nu/\delta$'); ax[1].loglog(Rtau, 1/Rtau*0, 'w'); ax[1].set(xlabel=r'$Re_\tau$', ylabel=r'$\delta_\nu/\delta=1/Re_\tau$', xlim=(100, 3e4), ylim=(3e-5, 1e-2))
fig.tight_layout(); save(fig, 'ch11_Retau_Reb', params=dict(Dean='Cf=0.073 Re_b^-0.25', DNS='Re_tau=180,395 with Re_b=5600,13750 (rounded literature values)'))
print('Retau(Re_b=1e5)=', 1e5/2*np.sqrt(0.073*1e5**-.25/2))
# BL thickness
def blas():
    s = solve_ivp(lambda e, y: [y[1], y[2], -0.5*y[0]*y[2]], [0, 10], [0, 0, 0.332057336], rtol=1e-10, dense_output=True); return s
s = blas(); e = np.linspace(0, 8, 800); fp = s.sol(e)[1]
ds = trapezoid(1-fp, e); th = trapezoid(fp*(1-fp), e); print('Blasius delta*, theta, H', ds, th, ds/th, 'delta99', e[np.argmax(fp > 0.99)])
eta = np.linspace(0, 1, 800); u7 = eta**(1/7); print('1/7: ', trapezoid(1-u7, eta), trapezoid(u7*(1-u7), eta))
fig, ax = plt.subplots(1, 2, figsize=(6.6, 3.1))
ax[0].plot(fp, e/ e[np.argmax(fp > 0.99)], 'k-', label='Blasius (laminar)'); ax[0].plot(u7, eta, 'r--', label=r'$1/7$ power law (turbulent)')
ax[0].set(xlabel=r'$u/U_\infty$', ylabel=r'$y/\delta_{99}$', xlim=(0, 1.0), ylim=(0, 1.2)); ax[0].legend(loc='lower right', fontsize=8)
ax[1].plot(1-u7, eta, 'b--', label=r'$1-u/U_\infty$ (displacement)'); ax[1].plot(u7*(1-u7), eta, 'r-', label=r'$(u/U_\infty)(1-u/U_\infty)$ (momentum)')
ax[1].fill_betweenx(eta, 0, 1-u7, color='b', alpha=0.1); ax[1].fill_betweenx(eta, 0, u7*(1-u7), color='r', alpha=0.15)
ax[1].set(xlabel='integrand', ylabel=r'$y/\delta$', xlim=(0, 1.0), ylim=(0, 1.0)); ax[1].legend(loc='upper right', fontsize=7.5)
fig.tight_layout(); save(fig, 'ch11_bl_thickness', params=dict(note='Blasius via shooting f(0)=0, f\'\'(0)=0.33206; 1/7 power law'))
# Lumley triangle
def etaxi(b): b = np.array(b, float); return np.sqrt((b**2).sum()/6), np.cbrt((b**3).sum()/6)
s_ = np.linspace(-1/6, 1/3, 100)
ax_ = [etaxi([2*s, -s, -s]) for s in s_]  # axisymmetric (s>0: one large=prolate; s<0: oblate)
twoC = [etaxi([a, 1/3-a, -1/3]) for a in np.linspace(1/6, 2/3, 100)]
fig, ax = plt.subplots(figsize=(4.6, 3.2))
ax.plot([p[1] for p in ax_], [p[0] for p in ax_], 'k-'); ax.plot([p[1] for p in twoC], [p[0] for p in twoC], 'k-')
for nm, b, mk, dx in [('isotropic', [0, 0, 0], 'ko', 0.01), ('1-component', [2/3, -1/3, -1/3], 'ro', -0.06), ('2-comp. isotropic', [1/6, 1/6, -1/3], 'bs', 0.0),
                      ('2-component axisym.', [-1/3, -1/3, 2/3], 'k^', 0)][:3]:
    h, x = etaxi(b); ax.plot(x, h, mk); ax.annotate(nm, (x, h), xytext=(x+dx+0.01 if dx >= 0 else x+dx-0.01, h+0.015), fontsize=7.5, ha='left' if dx >= 0 else 'right')
bl = [0.66-1/3, 0.12-1/3, 0.22-1/3]; h, x = etaxi(bl); ax.plot(x, h, 'gD'); ax.annotate('log layer (typical)', (x, h), xytext=(x+0.01, h-0.025), fontsize=7.5)
ax.text(0.17, 0.05, 'axisym. contraction\n(prolate, cigar)', fontsize=7, color='gray', ha='left'); ax.text(-0.2, 0.05, 'axisym. expansion\n(oblate, pancake)', fontsize=7, color='gray', ha='left')
ax.set(xlabel=r'$\xi=(b_{ij}b_{jk}b_{ki}/6)^{1/3}$', ylabel=r'$\eta=(b_{ij}b_{ij}/6)^{1/2}$', xlim=(-0.22, 0.42), ylim=(0, 0.40))
fig.tight_layout(); save(fig, 'ch11_lumley', params=dict(note='eta,xi per Pope; log-layer point from approximate rms ratios'))
