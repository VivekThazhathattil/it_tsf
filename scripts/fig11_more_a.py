import numpy as np, figstyle as fs
from figstyle import plt, LS
def sv(fig, *a, **k):
    fig.tight_layout(); return fs.save(fig, *a, **k)
from scipy.integrate import cumulative_trapezoid as ct, trapezoid as tz
from scipy.optimize import brentq
def chan(Rt, kap=0.41, A=26.):
    yp = np.concatenate([np.linspace(0, 5, 2000, endpoint=False), np.geomspace(5, Rt, 40000)])
    t = 1-yp/Rt; l = np.minimum(kap*yp*(1-np.exp(-yp/A)), Rt*(0.14-0.08*t**2-0.06*t**4))
    G = 2*t/(1+np.sqrt(1+4*l**2*t)); return yp, ct(G, yp, initial=0), G, l**2*G*G
Rts = [180, 395, 1000, 5200, 2e4]; res = []
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
for Rt, c, l in zip(Rts, 'krbcm', LS):
    yp, U, G, uv = chan(Rt); eta = yp/Rt; Ub = tz(U, eta); Reb = Ub*Rt; Cf = 2/Ub**2
    turb = 6*tz((1-eta)*uv, eta)/Ub**2; lam = 6/Reb; res.append((Rt, Reb, Ub, Cf, lam, turb)); print('Rt %g Reb %.0f Ub+ %.2f Cf %.5f lam %.5f turb %.5f sum %.5f' % (Rt, Reb, Ub, Cf, lam, turb, lam+turb))
    ax[0].plot(eta, (1-eta)*uv, color=c, ls=l, label=r'$\mathrm{Re}_\tau=%g$' % Rt)
ax[0].set_xlabel(r'$y/\delta$'); ax[0].set_ylabel(r"$(1-y/\delta)(-\overline{u'v'})/u_\tau^2$"); ax[0].legend(fontsize=8); ax[0].set_xlim(0, 1)
R = np.array(res); ax[1].loglog(R[:, 1], R[:, 3], 'ko-', label=r'$C_f$ (total)'); ax[1].loglog(R[:, 1], R[:, 4], 'r--s', label=r'laminar part $6/\mathrm{Re}_b$'); ax[1].loglog(R[:, 1], R[:, 5], 'b-.^', label='turbulent part')
ax[1].set_xlabel(r'$\mathrm{Re}_b=U_b\delta/\nu$'); ax[1].set_ylabel('$C_f$'); ax[1].legend(fontsize=8)
sv(fig, 'ch11_more_fik', params=dict(model='mixing length channel', Rts=Rts))
# bulk velocity vs Re_tau
kap, B = .41, 5.2; Rt = np.geomspace(100, 1e5, 40); Ub = []; 
for r in Rt: yp, U, G, uv = chan(r) if r < 2e4 else chan(r); Ub.append(tz(U, yp/r))
Ub = np.array(Ub); fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].semilogx(Rt, Ub, 'k-', label='mixing-length model'); ax[0].semilogx(Rt, np.log(Rt)/kap+B-1/kap, 'r--', label=r'$\kappa^{-1}(\ln\mathrm{Re}_\tau-1)+B$')
ax[0].set_xlabel(r'$\mathrm{Re}_\tau=u_\tau\delta/\nu$'); ax[0].set_ylabel(r'$U_b^+=U_b/u_\tau$'); ax[0].legend(fontsize=8)
Reb = Ub*Rt; Rt_est = [brentq(lambda r: (np.log(r)/kap+B-1/kap)*r-rb, 20, 1e7) for rb in Reb]
ax[1].loglog(Reb, Rt, 'k-', label='model'); ax[1].loglog(Reb, Rt_est, 'r--', label='from log-law formula'); ax[1].loglog(Reb, 0.09*(2*Reb)**.88, 'b:', label=r'$0.09\,\mathrm{Re}_{2\delta}^{0.88}$ (quoted)')
ax[1].set_xlabel(r'$\mathrm{Re}_b=U_b\delta/\nu$'); ax[1].set_ylabel(r'$\mathrm{Re}_\tau$'); ax[1].legend(fontsize=8)
sv(fig, 'ch11_more_utau')
for r in (180, 1000, 5200): i = np.argmin(abs(Rt-r)); print('Rt', Rt[i], 'Ub+', Ub[i], 'Reb', Reb[i], 'Rt/Reb^.88 fit', Rt[i]/(2*Reb[i])**.88)
# diagnostic function and composite
kapi = 1/kap; fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
for Rt_, c, l in zip((550, 5200, 2e4), 'krb', LS):
    yp, U, G, uv = chan(Rt_); m = yp > 1; ax[0].semilogx(yp[m], yp[m]*G[m], color=c, ls=l, label=r'$\mathrm{Re}_\tau=%g$' % Rt_)
ax[0].axhline(kapi, color='g', ls=':'); ax[0].text(1.2, kapi+.1, r'$1/\kappa=2.44$'); ax[0].set_xlabel('$y^+$'); ax[0].set_ylabel(r'$\Gamma=y^+\,\mathrm{d}U^+/\mathrm{d}y^+$'); ax[0].legend(fontsize=8, loc='upper right'); ax[0].set_ylim(0, 4)
yv = np.geomspace(0.1, 1e4, 500); Re = np.log(1+kap*yv)/kap+7.8*(1-np.exp(-yv/11)-yv/11*np.exp(-yv/3))
ax[1].semilogx(yv, Re, 'k-', label='Reichardt'); ax[1].semilogx(yv, yv, 'r--', label=r'$U^+=y^+$'); ax[1].semilogx(yv[yv > 8], np.log(yv[yv > 8])/kap+B, 'b-.', label=r'$\kappa^{-1}\ln y^++B$')
ax[1].set_ylim(0, 30); ax[1].set_xlabel('$y^+$'); ax[1].set_ylabel('$U^+$'); ax[1].legend(fontsize=8)
sv(fig, 'ch11_more_diag')
d = Re - (np.log(yv)/kap+B); print('Reichardt minus log at y+=100,1000:', np.interp([100, 1000], yv, d), 'gamma Reichardt y+=100', 100*np.gradient(Re, yv)[np.argmin(abs(yv-100))])
# turbulent flat plate
Rx = np.geomspace(1e5, 1e8, 100); dl = 4.91/np.sqrt(Rx); dt_ = 0.371*Rx**-.2; cfl = 0.664*2/np.sqrt(Rx)/1*0.5*2; cfl = 0.664/np.sqrt(Rx); cft = 0.0576*Rx**-.2
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2)); ax[0].loglog(Rx, dl, 'k-', label='laminar $4.91\\,\\mathrm{Re}_x^{-1/2}$'); ax[0].loglog(Rx, dt_, 'r--', label='turbulent $0.371\\,\\mathrm{Re}_x^{-1/5}$')
ax[0].set_xlabel(r'$\mathrm{Re}_x=U_\infty x/\nu$'); ax[0].set_ylabel(r'$\delta/x$'); ax[0].legend(fontsize=8)
ax[1].loglog(Rx, cfl, 'k-', label='laminar $0.664\\,\\mathrm{Re}_x^{-1/2}$'); ax[1].loglog(Rx, cft, 'r--', label='turbulent $0.0576\\,\\mathrm{Re}_x^{-1/5}$')
ax[1].set_xlabel(r'$\mathrm{Re}_x$'); ax[1].set_ylabel('$c_f$'); ax[1].legend(fontsize=8)
sv(fig, 'ch11_more_bl'); Rx0 = 2e6; print('x=1m', 4.91/np.sqrt(Rx0), .371*Rx0**-.2, 0.664/np.sqrt(Rx0), .0576*Rx0**-.2, 0.371**-.25, (0.2893)**.8)
# lift-up
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2)); b = 1.; y = np.linspace(0, 4, 40); z = np.linspace(0, 2*np.pi, 60); Y, Z = np.meshgrid(y, z, indexing='ij')
h = lambda y: y**2*np.exp(-y**2); hp = lambda y: (2*y-2*y**3)*np.exp(-y**2)
V = np.cos(Z)*h(Y); W = -np.sin(Z)*hp(Y); Uu = -V
cs = ax[0].contourf(Z, Y, Uu, levels=np.linspace(-.5, .5, 11), cmap='RdBu_r'); ax[0].quiver(Z[::3, ::3], Y[::3, ::3], W[::3, ::3], V[::3, ::3], scale=8)
ax[0].set_xlabel(r'$\beta z$'); ax[0].set_ylabel('$y$ (arb. units)'); fig.colorbar(cs, ax=ax[0], label=r"$u'/(S t)$")
tp = np.linspace(0, 1500, 400)
for lz, c, l in zip((50, 100, 200), 'rkb', ('--', '-', '-.')):
    nb = (2*np.pi/lz)**2; tau = nb*tp; ax[1].plot(tp, tau*np.exp(-tau)*np.exp(1), color=c, ls=l, label=r'$\lambda_z^+=%d$' % lz)
ax[1].set_xlabel('$t^+=tu_\\tau^2/\\nu$'); ax[1].legend(fontsize=8); ax[1].set_ylabel(r"streak amplitude $u'/u'_{\max}$")
sv(fig, 'ch11_more_liftup'); nb = (2*np.pi/100)**2; print('lz+=100: nu b^2', nb, 't_opt+', 1/nb, 'gain S/(nu b^2 e)', 1/(nb*np.e))
# grids
Rtv = np.geomspace(180, 1e5, 40)
def Ny(Rt, a=0.04): return 2*np.log(1+a*Rt)/a   # two halves, dy+ = 1+a y+
Nd = (2*np.pi*Rtv/10)*(np.pi*Rtv/5)*Ny(Rtv); Nw = (2*np.pi*Rtv/50)*(np.pi*Rtv/20)*60
Nm = (2*np.pi*20)*(np.pi*20)*40*np.ones_like(Rtv)
fig, ax = plt.subplots(figsize=(5.2, 3.3)); ax.loglog(Rtv, Nd, 'k-', label='DNS'); ax.loglog(Rtv, Nw, 'r--', label='wall-resolved LES'); ax.loglog(Rtv, Nm, 'b-.', label='wall-modelled LES')
ax.set_xlabel(r'$\mathrm{Re}_\tau$'); ax.set_ylabel('grid points $N$'); ax.legend(fontsize=8)
sv(fig, 'ch11_more_grid')
for r in (180, 1000, 5200, 1e5): print('Rt', r, 'DNS %.2e' % ((2*np.pi*r/10)*(np.pi*r/5)*Ny(r)), 'WRLES %.2e' % ((2*np.pi*r/50)*(np.pi*r/20)*60), 'WMLES %.2e' % (2*np.pi*20*np.pi*20*40), 'Ny', Ny(r))
# rough
Dn = np.geomspace(3e3, 1e8, 300)
def colebrook(Re, e):
    f = 0.02
    for _ in range(100): f = (-2*np.log10(e/3.7+2.51/(Re*np.sqrt(f))))**-2
    return f
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2)); lam = np.geomspace(3e2, 2e3, 20)
ax[0].loglog(lam, 64/lam, 'g:', label='laminar $64/\\mathrm{Re}$')
for e, c, l in zip((0, 1e-4, 1e-3, 1e-2), 'krbc', LS): ax[0].loglog(Dn, colebrook(Dn, e), color=c, ls=l, label=r'$k_s/D=%g$' % e if e else 'smooth')
ax[0].set_xlabel(r'$\mathrm{Re}_D=U_bD/\nu$'); ax[0].set_ylabel('Darcy $f$'); ax[0].legend(fontsize=7)
yp = np.geomspace(1, 1e4, 300)
smooth = np.log(1+kap*yp)/kap+7.8*(1-np.exp(-yp/11)-yp/11*np.exp(-yp/3)); ax[1].semilogx(yp, smooth, 'k-', label='smooth')
for ks, c, l in zip((20, 100, 1000), 'rbc', LS[1:]):
    m = yp > 2*ks*0+1; dU = np.log(ks)/kap-3.3; ax[1].semilogx(yp[yp > 0.5*ks+3], np.log(yp[yp > 0.5*ks+3])/kap+B-dU, color=c, ls=l, label=r'$k_s^+=%d$, $\Delta U^+=%.1f$' % (ks, dU))
ax[1].set_ylim(0, 30); ax[1].set_xlabel('$y^+$'); ax[1].set_ylabel('$U^+$'); ax[1].legend(fontsize=7)
sv(fig, 'ch11_more_rough')
# check Prandtl-Nikuradse from log law
for r in (30, 100, 1000): Ubp = np.log(r)/kap+8.5-1.5/kap; print('R/ks', r, '1/sqrt f', Ubp/np.sqrt(8), 'PN', 2*np.log10(r)+1.74)
print('f colebrook Re=1e5 smooth', colebrook(1e5, 0), ' Re=1e5 e=1e-3', colebrook(1e5, 1e-3), 'fully rough 1e-3', (-2*np.log10(1e-3/3.7))**-2)
