import numpy as np, figstyle as fs
from scipy.integrate import solve_ivp
from scipy.stats import norm
plt = fs.plt
rng = np.random.default_rng(21)
# ---- A Spalart-Allmaras log layer
cb1, cb2, sg, cw2, cw3, cv1 = 0.1355, 0.622, 2/3, 0.3, 2.0, 7.1; kap = 0.41
cw1 = cb1/kap**2+(1+cb2)/sg; print('cw1 derived', cw1)
print('kappa from cw1=3.0:', np.sqrt(cb1/(3.0-(1+cb2)/sg)), ' kappa from cw1=3.239:', np.sqrt(cb1/(3.239-(1+cb2)/sg)))
y = np.logspace(0, 4.5, 4000); nut_t = kap*y   # nu_tilde = kappa u_tau y (units u_tau=1, nu=1)
chi = nut_t; fv1 = chi**3/(chi**3+cv1**3); fv2 = 1-chi/(1+chi*fv1); Sdim = 1/(1+nut_t*fv1)   # total stress =1 => U' = 1/(1+nu_t)
Stil = Sdim+nut_t/(kap**2*y**2)*fv2; Stil = np.maximum(Stil, 0.3*Sdim)
r = np.minimum(nut_t/(Stil*kap**2*y**2), 10); g = r+cw2*(r**6-r); fw = g*((1+cw3**6)/(g**6+cw3**6))**(1/6)
prod = cb1*Stil*nut_t; dif = (1/sg)*(np.gradient((1+nut_t)*np.gradient(nut_t, y), y)+cb2*np.gradient(nut_t, y)**2); des = cw1*fw*(nut_t/y)**2
res = (prod+dif-des)
for y0 in (30, 100, 1000, 1e4): k = np.argmin(abs(y-y0)); print('y+', y0, 'prod', prod[k], 'diff', dif[k], 'destr', des[k], 'resid/destr', res[k]/des[k], 'fv1', fv1[k], 'nut/(kappa y)', fv1[k])
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.1)); des3 = 3.0*fw*(nut_t/y)**2; ax[0].semilogx(y, res/des, 'k-', label='$c_{w1}=3.239$ (derived)'); ax[0].semilogx(y, (prod+dif-des3)/des3, 'r--', label='$c_{w1}=3.0$'); ax[0].set_xlabel('$y^+$'); ax[0].set_ylabel('balance residual / destruction'); ax[0].set_ylim(-0.2, 0.3); ax[0].set_xlim(10, 3e4); ax[0].legend(fontsize=8)
ax[1].loglog(y, fv1*kap*y, 'k-', label='$\\nu_t/\\nu=\\tilde\\nu f_{v1}/\\nu$'); ax[1].loglog(y, kap*y, 'r--', label='$\\kappa y^+$'); ax[1].set_xlabel('$y^+$'); ax[1].set_ylabel('$\\nu_t/\\nu$'); ax[1].legend(); ax[1].set_xlim(1, 1e3); ax[1].set_ylim(1e-3, 1e3); fig.tight_layout(); fs.save(fig, 'ch12_more6_sa')
# ---- B Richards-Hoxey
Cmu, sge, C1, C2, sgk = 0.09, 1.3, 1.44, 1.92, 1.0; us = 0.35; z0 = 0.03
z = np.linspace(0.5, 200, 20001)
def resid(kap_, sge_):
    U = us/kap_*np.log((z+z0)/z0); k = us**2/np.sqrt(Cmu)*np.ones_like(z); eps = us**3/(kap_*(z+z0)); nut = Cmu*k**2/eps; dU = np.gradient(U, z)
    P = nut*dU**2; rk = np.gradient(nut/sgk*np.gradient(k, z), z)+P-eps; re = np.gradient(nut/sge_*np.gradient(eps, z), z)+(C1*P-C2*eps)*eps/k
    rm = np.gradient(nut*dU, z); return rk/eps, re/(eps**2/k), rm
kst = np.sqrt(sge*np.sqrt(Cmu)*(C2-C1)); print('k-eps log-layer kappa with standard constants', kst)
sge_new = kap**2/(np.sqrt(Cmu)*(C2-C1)); print('sigma_eps needed for kappa=0.41', sge_new)
sl = slice(200, 20000, 2000)
a1 = resid(kap, sge); a2 = resid(kap, sge_new)
a1[2][:5]=0; a1[2][-5:]=0
print('eps-equation relative residual (std, kappa=0.41):', a1[1][sl].round(4)); print('with sigma_eps adjusted:', a2[1][sl].round(5)); print('k eq resid', a1[0][sl].round(5), 'mom', np.abs(a1[2]).max())
zz = 10.0; Uz = us/kap*np.log((zz+z0)/z0); kk = us**2/np.sqrt(Cmu); ee = us**3/(kap*(zz+z0)); print('z=10 m: U', Uz, 'k', kk, 'eps', ee, 'nut', kap*us*(zz+z0), 'I', np.sqrt(2*kk/3)/Uz, 'U at 100 m', us/kap*np.log((100+z0)/z0), 'eps at 100', us**3/(kap*(100+z0)))
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.1)); zp = np.linspace(1, 100, 400); 
ax[0].plot(us/kap*np.log((zp+z0)/z0), zp, 'k-', label='$U$ (m/s)'); ax[0].plot(100*us**3/(kap*(zp+z0)), zp, 'r--', label='$100\\,\\varepsilon$ (m$^2$/s$^3$)'); ax[0].plot(np.full_like(zp, kk), zp, 'b-.', label='$k$ (m$^2$/s$^2$)'); ax[0].set_xlabel('profile value'); ax[0].set_ylabel('height $z$ (m)'); ax[0].legend(fontsize=8)
ax[1].plot(a1[1], z, 'k-', label='standard $\\sigma_\\varepsilon=1.3$'); ax[1].plot(a2[1], z, 'r--', label='$\\sigma_\\varepsilon=%.3f$' % sge_new); ax[1].set_xlim(-0.2, 0.2); ax[1].set_ylim(0, 200); ax[1].set_xlabel('relative residual of the $\\varepsilon$ equation'); ax[1].set_ylabel('height $z$ (m)'); ax[1].legend(fontsize=8, loc='lower right'); fig.tight_layout(); fs.save(fig, 'ch12_more6_rh')
# ---- C random walk
Q = 1.0; K = 0.5; Uw = 5.0; x = 500.0; t = x/Uw; N = 400000; ns = 50; dt = t/ns; yy = np.zeros(N); zz_ = np.zeros(N)
for _ in range(ns): yy += np.sqrt(2*K*dt)*rng.standard_normal(N); zz_ += np.sqrt(2*K*dt)*rng.standard_normal(N)
print('plume sigma theory', np.sqrt(2*K*x/Uw), 'MC', yy.std(), zz_.std(), 'centreline C (g/m3) formula', Q/(4*np.pi*K*x))
bin_ = 2.0; mask = (np.abs(zz_) < bin_/2)&(np.abs(yy) < bin_/2); Cmc = mask.mean()*Q/(Uw*bin_*bin_); print('MC centreline C in', bin_, 'm cell', Cmc, 'formula', Q/(4*np.pi*K*x)*np.exp(0)); print('Pe = U x/K', Uw*x/K)
H = 100.0; K0 = 2.0; Kf = lambda z: K0*(0.1+z/H); Kp = K0/H; res_ = {}
for name in ('naive', 'drift'):
    z = rng.uniform(0, H, 20000); dt = 5.0; T = 3e4
    for _ in range(int(T/dt)):
        z = z+(Kp*dt if name == 'drift' else 0)+np.sqrt(2*Kf(z)*dt)*rng.standard_normal(z.size)
        z = np.where(z < 0, -z, z); z = np.where(z > H, 2*H-z, z)
    res_[name] = z; print(name, 'fraction in lowest 10%:', np.mean(z < 0.1*H), ' lowest 2%:', np.mean(z < 0.02*H))
print('naive prediction (density ~ 1/K):', np.log(2)/np.log(11), ' well-mixed 0.1')
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.1)); yb = np.linspace(-40, 40, 81); ax[0].hist(yy, bins=yb, density=True, color='0.8', label='random walk'); ax[0].plot(yb, norm.pdf(yb, scale=10), 'k-', label='Gaussian, $\\sigma_y=\\sqrt{2Kx/U}$'); ax[0].set_xlabel('$y$ (m)'); ax[0].set_ylabel('probability density (1/m)'); ax[0].legend(fontsize=8)
zb = np.linspace(0, H, 26)
for name, st in (('naive', 'r'), ('drift', 'b')): h, _ = np.histogram(res_[name], bins=zb, density=True); ax[1].step(zb[:-1], h*H, st, where='post', label=name+(' (no drift term)' if name == 'naive' else ' (with $K^\\prime\\Delta t$)'))
ax[1].plot(zb, 1/(np.log(11)/H*H*(0.1+zb/H))*1.0/ (1) * (1/ (H)) * H / 1, 'k:', label='$\\propto1/K$'); ax[1].axhline(1, color='k', lw=0.6); ax[1].set_ylim(0, 3.5); ax[1].set_xlabel('height $z$ (m)'); ax[1].set_ylabel('particle density $\\times H$'); ax[1].legend(fontsize=8); fig.tight_layout(); fs.save(fig, 'ch12_more6_walk')
# ---- D k-omega log layer
al, be, bs, sgw, sgk_ = 5/9, 3/40, 9/100, 0.5, 0.5
kw2 = (be/bs-al)*np.sqrt(bs)/sgw; print('k-omega (Wilcox 1988 constants) kappa^2', kw2, 'kappa', np.sqrt(kw2))
us = 1.0; k0 = us**2/np.sqrt(bs); yv = np.linspace(0.5, 100, 20001); kk_ = np.sqrt(kw2); om = us/(np.sqrt(bs)*kk_*yv); nut = k0/om; dU = us**2/nut
rk = np.gradient(sgk_*nut*np.gradient(np.full_like(yv, k0), yv), yv)+nut*dU**2-bs*k0*om; rw = np.gradient(sgw*nut*np.gradient(om, yv), yv)+al*dU**2-be*om**2
print('k-omega residuals (relative to destruction): k', np.abs(rk/(bs*k0*om)).max(), 'omega', np.abs(rw[100:-100]/(be*om[100:-100]**2)).max(), 'nu_t/(kappa u y)', (nut/(kk_*us*yv)).mean())
print('k-eps comparison: omega = eps/(Cmu k) = u/(kappa sqrt(Cmu) y)')
print('Wilcox kappa if sigma_omega=0.5 vs 2:', np.sqrt((be/bs-al)*np.sqrt(bs)/0.5), np.sqrt((be/bs-al)*np.sqrt(bs)/2.0))
fig, ax = plt.subplots(); ax.loglog(yv, om, 'k-', label='$\\omega=u_\\tau/(\\sqrt{\\beta^*}\\kappa y)$'); ax.loglog(yv, nut/ (kk_*us), 'r--', label='$\\nu_t/(\\kappa u_\\tau)=y$'); ax.set_xlabel('$y$ (arbitrary length units, $u_\\tau=1$)'); ax.set_ylabel('model quantity'); ax.legend(); fig.tight_layout(); fs.save(fig, 'ch12_more6_kw')
# ---- IV2 closure problem
mu = 1.0; sd = 1.2/np.sqrt(12); u0 = rng.uniform(0.4, 1.6, 2000000); ts = np.linspace(0, 8, 81); Um = []; vm = []; m3 = []
for t_ in ts:
    u = u0/(1+u0*t_); Um.append(u.mean()); vm.append(u.var()); m3.append(np.mean((u-u.mean())**3))
Um = np.array(Um); vm = np.array(vm); m3 = np.array(m3)
naive = 1/(1+ts*mu)
def rhs(t, s): U, v = s; return [-U*U-v, -4*U*v]
s2 = solve_ivp(rhs, [0, 8], [mu, sd**2], t_eval=ts, rtol=1e-10).y
for t_ in (1, 2, 5, 8): k = np.argmin(abs(ts-t_)); print('t', t_, 'exact <u>', Um[k], 'naive U0 closure', naive[k], 'rel err %', 100*(naive[k]/Um[k]-1), 'second-order closure', s2[0][k], 'rel err %', 100*(s2[0][k]/Um[k]-1), ' exact var', vm[k], 'closure var', s2[1][k], 'third moment', m3[k])
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.1)); ax[0].plot(ts, Um, 'k-', label='exact mean $\\langle u\\rangle$'); ax[0].plot(ts, naive, 'r--', label='no fluctuation term'); ax[0].plot(ts, s2[0], 'b-.', label='second-order, $\\langle u\'^3\\rangle=0$'); ax[0].set_xlabel('time $t$ (units of $1/u_0$)'); ax[0].set_ylabel('mean $\\langle u\\rangle$'); ax[0].legend(fontsize=8)
ax[1].plot(ts, vm, 'k-', label="exact $\\langle u'^2\\rangle$"); ax[1].plot(ts, s2[1], 'b-.', label='second-order closure'); ax[1].plot(ts, np.abs(m3), 'r--', label="exact $|\\langle u'^3\\rangle|$"); ax[1].set_xlabel('time $t$'); ax[1].set_ylabel('central moments'); ax[1].legend(fontsize=8); fig.tight_layout(); fs.save(fig, 'ch12_more6_closure')
# ---- IV1 constants
print('Cmu from (u v/k)^2 =', 0.3**2, ' C2 from decay n=1.25:', (1.25+1)/1.25, ' n for C2=1.92:', 1/(1.92-1), ' kappa^2 for std:', sge*np.sqrt(Cmu)*(C2-C1), ' C1 for kappa=0.41:', C2-0.41**2/(sge*np.sqrt(Cmu)), 'sk/eps equilibrium', np.sqrt((C2-1)/(C1-1)/(4*Cmu)))
