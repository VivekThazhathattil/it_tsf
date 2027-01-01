"""ch11 round 4: Couette vs channel (mixing-length model), Reynolds analogy vs Pr, Stokes layer, pipe entrance, Gaussian-smoothed gradient diffusion."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
from scipy.integrate import quad
k, r, b, c, m, g = 'k', 'r', 'b', 'c', 'm', 'g'; LS = fs.LS
kap, Ap = 0.41, 26.
ell = lambda y: kap*y*(1-np.exp(-y/Ap))
def gsol(y, tau): l2 = ell(y)**2; return (-1+np.sqrt(1+4*l2*tau))/(2*l2)   # solves g + l2 g^2 = tau
def profile(Ret, couette, n=40000):
    y = np.concatenate([np.linspace(0, 10, 2000, endpoint=False), np.geomspace(10, Ret, n)]); tau = np.ones_like(y) if couette else 1-y/Ret
    gg = np.where(y > 0, gsol(np.maximum(y, 1e-12), tau), 1.); U = np.concatenate([[0], np.cumsum(0.5*(gg[1:]+gg[:-1])*np.diff(y))])
    nut = np.where(y > 0, (tau-gg)/np.maximum(gg, 1e-12), 0); return y, U, nut, gg, tau
print('1 Couette vs channel')
rows = {}
for Ret in (180, 1000, 5000):
    yc, Uc_, nc, gc, tc = profile(Ret, False); yw, Uw, nw, gw, tw = profile(Ret, True)
    Ub = np.trapezoid(Uc_, yc)/Ret
    print(Ret, 'channel Uc+', Uc_[-1], 'Ub+', Ub, 'Cf_b', 2/Ub**2, '| Couette Uw+', Uw[-1], 'Cf_w', 2/Uw[-1]**2, 'Re_w', Uw[-1]*Ret, 'nut+ centre', nw[-1], 'chan nut+ max', nc.max(), 'Uw-Uc', Uw[-1]-Uc_[-1])
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.3))
yc, Uc_, nc, gc, tc = profile(1000, False); yw, Uw, nw, gw, tw = profile(1000, True)
ax[0].semilogx(yc[1:], Uc_[1:], k, label='channel'); ax[0].semilogx(yw[1:], Uw[1:], r, ls=LS[1], label='Couette')
ax[0].set_xlim(1,1000); ax[0].set_ylim(0,25); ax[0].set_xlabel('$y^+$'); ax[0].set_ylabel('$U^+$'); ax[0].legend(loc='upper left', fontsize=8)
ax[1].plot(yc/1000, nc, k, label='channel'); ax[1].plot(yw/1000, nw, r, ls=LS[1], label='Couette')
ax[1].set_xlabel('$y/\\delta$'); ax[1].set_ylabel('$\\nu_t/\\nu$'); ax[1].legend(loc='upper left', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch11_more4_couette', params=dict(kappa=kap, A=Ap, Re_tau=1000))
# ---- 2 heat transfer in constant-flux layer
print('2 Reynolds analogy')
Prt = 0.9
y = np.concatenate([np.linspace(0, 10, 4000, endpoint=False), np.geomspace(10, 1e4, 60000)]); gg = np.where(y > 0, gsol(np.maximum(y, 1e-12), 1.), 1.)
nut = np.where(y > 0, (1-gg)/np.maximum(gg, 1e-12), 0); cum = lambda f: np.concatenate([[0], np.cumsum(0.5*(f[1:]+f[:-1])*np.diff(y))])
Up = cum(gg)
def Theta(Pr): return cum(1/(1/Pr+nut/Prt))
tab = {}
for Pr in (0.71, 7., 100.):
    Th = Theta(Pr); i = np.searchsorted(y, 1000); tab[Pr] = (Up[i], Th[i]); print(' Pr', Pr, 'U+(1000)', Up[i], 'Theta+', Th[i], 'ratio U/Theta', Up[i]/Th[i], 'Theta+(30)', Th[np.searchsorted(y, 30)])
i100 = np.searchsorted(y, 1e4)
Prs = np.logspace(-1, 4, 26); T1 = np.array([Theta(P)[i100] for P in Prs])
# wall-layer part: Theta(1e4) - Prt/kap ln(1e4) behaviour; slope of the Pr-dependent offset
beta = T1 - T1[0]; sl = np.diff(np.log(T1[10:]-T1[0]))/np.diff(np.log(Prs[10:])); print(' local slope of (Theta-Theta(Pr=.1)) vs Pr', sl[-6:])
Pr_big = np.array([100., 300., 1000., 3000., 10000.]); Tb = np.array([Theta(P)[np.searchsorted(y, 100)] for P in Pr_big]); print(' slope at y+=100 for Pr 100..1e4', np.diff(np.log(Tb))/np.diff(np.log(Pr_big)))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.3))
for Pr, col, ls in [(0.71, k, LS[0]), (7., r, LS[1]), (100., b, LS[2])]:
    ax[0].semilogx(y[1:], Theta(Pr)[1:], color=col, ls=ls, label='$\\mathrm{Pr}=%g$' % Pr)
ax[0].semilogx(y[1:], Up[1:], color='0.5', ls=LS[3], label='$U^+$'); ax[0].set_xlim(1, 1e3); ax[0].set_yscale('log'); ax[0].set_ylim(0.5, 500)
ax[0].set_xlabel('$y^+$'); ax[0].set_ylabel('$\\Theta^+$'); ax[0].legend(fontsize=8, loc='lower right')
Pr2 = np.logspace(-1, 3, 40); ratio = np.array([Up[np.searchsorted(y, 1000)]/Theta(P)[np.searchsorted(y, 1000)] for P in Pr2])
ax[1].semilogx(Pr2, ratio, k); ax[1].axhline(1, color='0.6', lw=0.8); ax[1].set_xlabel('$\\mathrm{Pr}$'); ax[1].set_ylabel('$\\mathrm{St}/(C_f/2)$ at $y^+=1000$')
fig.tight_layout(); fs.save(fig, 'ch11_more4_heat', params=dict(Prt=Prt, kappa=kap, A=Ap))
# ---- 3 Stokes layer
print('3 Stokes')
Tp = np.array([30., 100., 300., 1000.]); print(' delta_s+', np.sqrt(Tp/np.pi), 'W+=12: stress ratio', 12*np.sqrt(2*np.pi/Tp))
ys = np.linspace(0, 40, 400); fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.3)); T0 = 100.
for ph, col, ls in [(0, k, LS[0]), (np.pi/2, r, LS[1]), (np.pi, b, LS[2]), (3*np.pi/2, c, LS[3])]:
    d = np.sqrt(T0/np.pi); ax[0].plot(np.exp(-ys/d)*np.cos(ph-ys/d), ys, color=col, ls=ls, label='$\\omega t=%.2g\\pi$' % (ph/np.pi))
ax[0].set_xlabel('$u/W$'); ax[0].set_ylabel('$y^+$'); ax[0].legend(fontsize=8, loc='upper right')
Tg = np.logspace(0, 4, 100); ax[1].loglog(Tg, np.sqrt(Tg/np.pi), k, label='Stokes thickness $\\delta_s^+$'); ax[1].loglog(Tg, Tg, r, ls=LS[1], label='$y^+=T^+$ (turnover time $=T$)')
ax[1].set_xlabel('period $T^+=Tu_\\tau^2/\\nu$'); ax[1].set_ylabel('height $y^+$'); ax[1].legend(fontsize=8, loc='upper left')
fig.tight_layout(); fs.save(fig, 'ch11_more4_stokes', params=dict(T0=T0))
# ---- 4 pipe entrance
print('4 entrance')
for Re in (1e4, 1e5, 1e6): print(' Re', Re, 'x/D derived', (0.5/0.371)**1.25*Re**0.25, ' 4.4Re^(1/6)', 4.4*Re**(1/6))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.3))
xD = np.linspace(0.01, 80, 400)
for Re, col, ls in [(1e4, k, LS[0]), (1e5, r, LS[1]), (1e6, b, LS[2])]:
    ax[0].plot(xD, np.minimum(2*0.371*xD*(Re*xD)**(-0.2), 1), color=col, ls=ls, label='$Re_D=10^{%d}$' % round(np.log10(Re)))
ax[0].set_xlabel('$x/D$'); ax[0].set_ylabel('$\\delta/R$'); ax[0].legend(fontsize=8, loc='lower right')
Rr = np.logspace(3.5, 7, 60); ax[1].loglog(Rr, (0.5/0.371)**1.25*Rr**0.25, k, label='boundary-layer merging'); ax[1].loglog(Rr, 4.4*Rr**(1/6), r, ls=LS[1], label='$4.4\\,Re_D^{1/6}$')
ax[1].set_xlabel('$Re_D$'); ax[1].set_ylabel('entrance length $L_e/D$'); ax[1].legend(fontsize=8, loc='upper left')
fig.tight_layout(); fs.save(fig, 'ch11_more4_entrance', params=dict(c=0.371))
# ---- 5 Gaussian-smoothed gradient
print('5 smoothing')
sw = np.linspace(0.0, 1.5, 61)
def exact(s):
    if s == 0: return 1.
    f = lambda z: np.exp(-z*z/2)/np.sqrt(2*np.pi)/np.cosh(s*z)**2
    return quad(f, -12, 12)[0]
ex = np.array([exact(s) for s in sw]); ser = 1-sw**2
for s in (0.25, 0.5, 1.0): print(' sigma/w', s, 'exact', exact(s), 'series', 1-s*s)
print(' log layer factor 1+kappa^2', 1+kap**2)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.3)); yy = np.linspace(-3, 3, 400)
ax[0].plot(np.tanh(yy), yy, k, label='$\\Theta=\\tanh(y/w)$'); ax[0].plot(1/np.cosh(yy)**2, yy, r, ls=LS[1], label='$w\\,d\\Theta/dy$')
ax[0].plot(np.exp(-yy**2/(2*0.5**2))/1.0, yy, b, ls=LS[2], label='window, $\\sigma=0.5w$')
ax[0].set_xlabel('profile value'); ax[0].set_ylabel('$y/w$'); ax[0].legend(fontsize=8, loc='upper left')
ax[1].plot(sw, ex, k, label='exact (Gaussian displacement)'); ax[1].plot(sw, ser, r, ls=LS[1], label='$1-\\sigma^2/w^2$'); ax[1].set_ylim(0, 1.05)
ax[1].set_xlabel('$\\sigma/w$'); ax[1].set_ylabel('flux / gradient-diffusion flux'); ax[1].legend(fontsize=8, loc='lower left')
fig.tight_layout(); fs.save(fig, 'ch11_more4_smooth', params=dict(profile='tanh'))
