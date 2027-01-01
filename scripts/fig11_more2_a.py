import numpy as np, figstyle as fs
from figstyle import plt, LS
from scipy.integrate import cumulative_trapezoid as cumtrz, trapezoid as trz
def sv(fig, *a, **k):
    fig.tight_layout(); return fs.save(fig, *a, **k)
kap, Bc = 0.41, 5.0
def reich(yp): return np.log(1+kap*yp)/kap+7.8*(1-np.exp(-yp/11)-(yp/11)*np.exp(-yp/3))
def wake(eta, Pi): return 2*Pi/kap*np.sin(np.pi*eta/2)**2
def channel(Ret, n=40000, outer='nik', A=26.0, couette=False):
    yp = np.concatenate([np.linspace(0, 5, 2000, endpoint=False), np.geomspace(5, Ret, n)]); eta = yp/Ret
    T = np.ones_like(yp) if couette else 1-eta
    if outer == 'nik': l = Ret*(0.14-0.08*(1-eta)**2-0.06*(1-eta)**4)
    else: l = np.minimum(kap*yp, 1e9)
    lp = l*(1-np.exp(-yp/A)); g = 2*T/(1+np.sqrt(1+4*lp**2*T))
    U = cumtrz(g, yp, initial=0); return yp, g, U, T
# ---------- A: matched asymptotics (model composite) ----------
Pi = 0.45
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.3))
yp = np.geomspace(1, 2e5, 800)
ax[0].semilogx(yp[yp < 15], yp[yp < 15], 'g:', lw=2, label=r'viscous $U^+=y^+$')
ax[0].semilogx(yp[(yp > 8)&(yp<3e4)], np.log(yp[(yp > 8)&(yp<3e4)])/kap+Bc, 'k-', lw=0.7, label=r'log law')
def comp(yp, Rt): return reich(yp)+wake(np.minimum(yp/Rt, 1), Pi)
for Rt, c_, ls in zip((500, 2000, 8000), 'rbm', ['--', '-.', ':']):
    m = yp <= Rt; ax[0].semilogx(yp[m], comp(yp[m], Rt), c_+ls, label=r'$\mathrm{Re}_\tau=%d$' % Rt)
ax[0].set_xlabel('$y^+$'); ax[0].set_ylabel('$U^+$'); ax[0].legend(fontsize=8, loc='upper left'); ax[0].set_ylim(0, 32); ax[0].set_xlim(1, 1e4)
for Rt, c_, ls in zip((500, 2000, 8000), 'rbm', ['--', '-.', ':']):
    e = np.geomspace(1e-3, 1, 300); Ue = comp(Rt, Rt); Uc = comp(e*Rt, Rt); m = e*Rt > 30
    ax[1].semilogx(e[m], (Ue-Uc)[m], c_+ls, label=r'$\mathrm{Re}_\tau=%d$' % Rt)
ax[1].set_xlabel(r'$y/\delta$'); ax[1].set_ylabel(r'$(U_e-U)/u_\tau$'); ax[1].legend(fontsize=8)
sv(fig, 'ch11_more2_matching', params=dict(kappa=kap, B=Bc, Pi=Pi))
print('A Ue+ Re2000', reich(2000)+wake(1,Pi), 'reich intercept', reich(200)-np.log(200)/kap)
# ---------- B: TKE budget in channel ----------
Ret = 1000; yp, g, U, T = channel(Ret); uv = T-g; P = uv*g
Ub = trz(U, yp)/Ret; print('B Uc+', U[-1], 'Ub+', Ub, 'Cf', 2/Ub**2, 'Peak P', P.max(), 'at y+', yp[np.argmax(P)])
I1 = trz(P, yp); I2 = trz(g**2, yp); print('B int P', I1, 'int g^2', I2, 'sum', I1+I2, 'Ub+', Ub, 'check int T g', trz(T*g, yp))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].semilogx(yp[1:], P[1:], 'k-', label=r'$\mathcal{P}^+$'); ax[0].semilogx(yp[1:], g[1:]**2, 'r--', label=r'$(\mathrm{d}U^+/\mathrm{d}y^+)^2$')
ax[0].set_xlabel('$y^+$'); ax[0].set_ylabel('wall units'); ax[0].legend(fontsize=8, loc='upper right'); ax[0].set_ylim(0, 0.4); ax[0].set_xlim(0.5, 1e4)
ax[1].semilogx(yp[1:], (yp*P)[1:], 'k-', label=r'$y^+\mathcal{P}^+$'); ax[1].axhline(1/kap, color='r', ls='--', label=r'$1/\kappa=2.44$')
ax[1].set_xlabel('$y^+$'); ax[1].set_ylabel(r'$y^+\mathcal{P}^+$'); ax[1].set_xlim(1, 1000); ax[1].set_ylim(0, 4); ax[1].legend(fontsize=8)
sv(fig, 'ch11_more2_budget', params=dict(Re_tau=Ret, model='van Driest-Nikuradse mixing length'))
for yy in (10, 12, 30, 100, 300): i = np.argmin(abs(yp-yy)); print('  y+', yy, 'P', P[i], 'yP', yp[i]*P[i], '-uv', uv[i], 'g', g[i])
# ---------- C: APG law of the wall ----------
def Uapg(p, y0=30.):
    ys = np.geomspace(y0, 300, 4000); s = np.sqrt(np.maximum(1+p*ys, 0)); return ys, np.log(y0)/kap+Bc+cumtrz(s/(kap*ys), ys, initial=0)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.3))
for p, c_, ls in zip((-0.005, 0, 0.005, 0.02, 0.05), 'cgkrb', ['-', ':', '-', '--', '-.']):
    ys, Uu = Uapg(p); mm = (1+p*ys > 0)
    ax[0].semilogx(ys[mm], Uu[mm], c_+ls, label=r'$p^+=%g$' % p); ax[1].semilogx(ys[mm], (ys*np.gradient(Uu, ys))[mm], c_+ls)
ax[0].set_xlabel('$y^+$'); ax[0].set_ylabel('$U^+$'); ax[0].legend(fontsize=8, loc='upper left'); ax[0].set_ylim(10, 36)
ax[1].set_xlabel('$y^+$'); ax[1].set_ylabel(r'$y^+\,\mathrm{d}U^+/\mathrm{d}y^+$'); ax[1].set_ylim(0, 8)
sv(fig, 'ch11_more2_apg', params=dict(kappa=kap, B=Bc, model='tau=tau_w+P'' y with mixing length'))
ys, Uu = Uapg(0.02); i = np.argmin(abs(ys-300)); print('C p=.02 U+ at 300', Uu[i], 'log', np.log(300)/kap+Bc, 'crossover 1/p', 1/0.02)
# closed form check
p = 0.02; s = lambda y: np.sqrt(1+p*y); F = lambda y: 2*s(y)+np.log((s(y)-1)/(s(y)+1)); i2 = np.argmin(abs(ys-500))
print(' closed form', (F(ys[i2])-F(30))/kap+np.log(30)/kap+Bc, Uu[i2])
# ---------- D: attached eddies MC ----------
rng = np.random.default_rng(3); delta = 1000.; Lx = 2**19*1.0; dx = 0.5; lam0 = 0.5
def signal(ycut, seed):
    r = np.random.default_rng(seed); N = r.poisson(Lx*lam0*(1/ycut-1/delta)); u = r.random(N)
    h = 1/(1/ycut-u*(1/ycut-1/delta)); x0 = r.random(N)*Lx; a = r.choice([-1., 1.], N)
    n = int(Lx/dx); d = np.zeros(n+1)
    i0 = (np.mod(x0-h/2, Lx)/dx).astype(int); i1 = (np.mod(x0+h/2, Lx)/dx).astype(int)
    np.add.at(d, i0, a); np.add.at(d, i1, -a); s = np.cumsum(d)[:n]
    wrap = np.cumsum(np.where(i1 < i0, a, 0)).max()*0
    # eddies that wrap contribute +a at start: handle by adding a for wrapped ones
    wr = i1 < i0; s += np.sum(a[wr]); return s
ys_ = np.array([1, 4, 16, 64, 256]); var = [signal(y, 1).var() for y in ys_]
print('D var', var, 'theory', lam0*np.log(delta/ys_))
from scipy.signal import welch
s1 = signal(1.0, 7); f, S = welch(s1, fs=1/dx, nperseg=2**16); k = 2*np.pi*f
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].plot(np.log(delta/ys_), var, 'ko', label='Monte Carlo'); xx = np.linspace(0, np.log(delta), 20); ax[0].plot(xx, lam0*xx, 'r--', label=r'$A\ln(\delta/y)$, $A=0.5$')
ax[0].set_xlabel(r'$\ln(\delta/y)$'); ax[0].set_ylabel(r'variance of $u$ (units of $u_\tau^2$)'); ax[0].legend()
kb = np.geomspace(k[1], k[-1], 60); idb = np.digitize(k[1:], kb); kS = np.array([np.mean((k[1:]*S[1:])[idb == j]) if np.any(idb == j) else np.nan for j in range(1, 60)]); ax[1].loglog(np.sqrt(kb[1:]*kb[:-1]), kS, 'k-', label=r'$kE(k)$, log-binned')
ax[1].axvline(2*np.pi/delta, color='b', ls='-.'); ax[1].axvline(2*np.pi/1.0, color='b', ls='-.')
ax[1].set_xlabel(r'$k$ (units of $1/y$)'); ax[1].set_ylabel(r'$k\,E(k)$'); ax[1].legend(fontsize=8, loc='lower left'); ax[1].set_ylim(1e-1, 1e1)
sv(fig, 'ch11_more2_attached', params=dict(delta=delta, lam0=lam0, Lx=Lx))
m = (k > 2*np.pi/delta*5) & (k < 2*np.pi/1.0*0.1); sl = np.polyfit(np.log(k[m]), np.log(S[m]), 1); print('D spectrum slope', sl[0])
# ---------- E: Clauser chart ----------
nu = 1e-6; ut = 0.04; dl = 0.05; Ret = ut*dl/nu; Pi_ = 0.5
ym = np.array([0.5, 0.7, 1.0, 1.4, 2.0, 3.0, 5.0, 8.0])*1e-3; ypm = ym*ut/nu; Um = ut*(reich(ypm)+wake(ym/dl, Pi_)-0*ym)
Ue = ut*(reich(Ret)+wake(1, Pi_)); print('E Ret', Ret, 'Ue', Ue, 'ypm', ypm, 'Cf', 2*(ut/Ue)**2)
from scipy.optimize import brentq
def fit(utg, ysel, kk): 
    return np.sum((Um[ysel]/utg-(np.log(ym[ysel]*utg/nu)/kk+Bc))**2)
def solve(sel, kk):
    from scipy.optimize import minimize_scalar
    return minimize_scalar(lambda u: fit(u, sel, kk), bounds=(0.02, 0.08), method='bounded').x
for kk in (0.38, 0.41):
    print(' kappa', kk, [ (n, solve(slice(0, n), kk)) for n in (4, 5, 6, 7, 8)])
sel = ypm > 30
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.3))
yy = np.geomspace(300, 2e4, 100)
for cf, c_, ls in zip((0.0024, 0.0028, 0.0032, 0.0036), 'bcrk', [':', '-.', '-', '--']):
    sq = np.sqrt(cf/2); ax[0].semilogx(yy, sq*(np.log(yy*sq)/kap+Bc), c_+ls, label=r'$C_f=%g$' % cf)
Cf_true = 2*(ut/Ue)**2; sq = np.sqrt(Cf_true/2)
ax[0].semilogx(ym*Ue/nu, Um/Ue, 'ks', ms=4, mfc='none', label='measured points')
ax[0].set_xlabel(r'$yU_e/\nu$'); ax[0].set_ylabel(r'$U/U_e$'); ax[0].legend(fontsize=8, loc='upper left'); ax[0].set_ylim(0.4, 1.0)
nn = np.arange(3, 9); ax[1].plot(nn, [100*(solve(slice(0, n), 0.41)/ut-1) for n in nn], 'k-o', ms=4, label=r'$\kappa=0.41$'); ax[1].plot(nn, [100*(solve(slice(0, n), 0.38)/ut-1) for n in nn], 'r--s', ms=4, label=r'$\kappa=0.38$')
ax[1].axhline(0, color='gray', lw=0.5); ax[1].set_xlabel('number of points used'); ax[1].set_ylabel(r'error in $u_\tau$ (\%)'); ax[1].legend()
sv(fig, 'ch11_more2_clauser', params=dict(nu=nu, ut=ut, delta=dl, Pi=Pi_))
# ---------- F: van Driest mixing length ----------
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.3))
for Rt, c_, ls in zip((180, 1000, 5000), 'krb', ['-', '--', '-.']):
    yp, g, U, T = channel(Rt); ax[0].semilogx(yp[1:], U[1:], c_+ls, label=r'$\mathrm{Re}_\tau=%d$' % Rt)
    Ub = trz(U, yp)/Rt; print('F Rt', Rt, 'Uc+', U[-1], 'Ub+', Ub, 'Re_b', Ub*Rt, 'Cf', 2/Ub**2)
yy = np.geomspace(1, 1e3, 200); ax[0].semilogx(yy[yy < 12], yy[yy < 12], 'g:', lw=2, label=r'$U^+=y^+$'); ax[0].semilogx(yy[yy > 20], np.log(yy[yy > 20])/kap+Bc, 'c-', lw=0.8, label='log law')
ax[0].set_xlabel('$y^+$'); ax[0].set_ylabel('$U^+$'); ax[0].legend(fontsize=7, loc='upper left'); ax[0].set_ylim(0, 30)
yc, gc, Uc, Tc = channel(1000, couette=True, outer='lin'); yh, gh, Uh, Th = channel(1000)
ax[1].semilogx(yh[1:], gh[1:]*yh[1:], 'k-', label='channel, $\\mathrm{Re}_\\tau=1000$'); ax[1].semilogx(yc[1:], gc[1:]*yc[1:], 'r--', label='Couette, $\\mathrm{Re}_\\tau=1000$')
ax[1].axhline(1/kap, color='b', ls='-.', lw=0.8, label=r'$1/\kappa$'); ax[1].set_xlabel('$y^+$'); ax[1].set_ylabel(r'$y^+\mathrm{d}U^+/\mathrm{d}y^+$'); ax[1].legend(fontsize=8); ax[1].set_ylim(0, 4)
sv(fig, 'ch11_more2_vandriest', params=dict(A=26, kappa=kap))
yq,gq,Uq,_=channel(1000); print('F intercept', Uq[np.argmin(abs(yq-100))]-np.log(100)/kap); print('F Couette Uc+', Uc[-1], 'channel Uc+', Uh[-1])
