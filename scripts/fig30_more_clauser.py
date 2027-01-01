"""ch30 more: (4) friction velocity from a mean profile by Clauser fit; (6) Reynolds-number conversions for channel flow."""
from figstyle import *
from fig30_more_model import *
from scipy.optimize import least_squares
rng = np.random.default_rng(3)
Rt = 1000; m = channel(Rt); nu = 1.5e-5; ut_true = 0.50; h = Rt*nu/ut_true
y = np.geomspace(0.4e-3, 0.8*h, 30); yp = y*ut_true/nu; U = np.interp(yp, m['yp'], m['U'])*ut_true*(1+0.005*rng.standard_normal(y.size))
def fit(ymax_over_h, kap=0.41, B=5.0, ymin_plus=50):
    k = (y*ut_true/nu >= ymin_plus) & (y <= ymax_over_h*h)
    f = lambda p: U[k]-p[0]*(np.log(y[k]*p[0]/nu)/kap+B)
    r = least_squares(f, [0.4]); return r.x[0], k.sum()
print('h(m)=', h, 'y range mm', y[[0, -1]]*1e3, 'y+ range', yp[[0, -1]])
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
u0, n0 = fit(0.2); print('fit y/h<0.2:', u0, n0)
ax[0].semilogx(yp, U/ut_true, 'ko', ms=3, label='synthetic data'); yy = np.geomspace(30, 800, 100)
ax[0].semilogx(yy, np.log(yy)/0.41+5.0, 'r--', label=r'log law $\kappa^{-1}\ln y^++B$ (true $u_\tau$)')
ax[0].semilogx(yy, np.log(yy*u0/ut_true)/0.41*u0/ut_true+5.0*u0/ut_true, 'b-.', label=r'fitted $u_\tau$ (Clauser)')
ax[0].set_xlabel(r'$y^+=yu_\tau/\nu$ (true $u_\tau$)'); ax[0].set_ylabel(r'$U/u_{\tau,\rm true}$'); ax[0].legend(fontsize=8, loc='upper left')
xs = np.array([0.1, 0.15, 0.2, 0.3, 0.5, 0.8]); errs = [100*(fit(x)[0]/ut_true-1) for x in xs]
errs2 = [100*(fit(x, kap=0.384, B=4.17)[0]/ut_true-1) for x in xs]; print(errs, errs2)
ax[1].plot(xs, errs, 'k-o', ms=3, label=r'$\kappa=0.41,\ B=5.0$'); ax[1].plot(xs, errs2, 'r--s', ms=3, label=r'$\kappa=0.384,\ B=4.17$')
ax[1].axhline(0, color='gray', lw=0.6); ax[1].set_xlabel(r'upper limit of fitted range, $y_{\max}/h$'); ax[1].set_ylabel(r'error in $u_\tau$ (%)'); ax[1].legend(fontsize=8)
fig.tight_layout(); save(fig, 'ch30_more_clauser', params=dict(Ret=Rt, nu=nu, ut=ut_true, noise=0.005, seed=3, ymin_plus=50))
# (6) Reynolds-number conversion
Rs = np.geomspace(100, 2e4, 40); mm = [channel(R, n=3000) for R in Rs]
Ub = np.array([q['Ub'] for q in mm]); Uc = np.array([q['Uc'] for q in mm]); Reb = 2*Rs*Ub; Rec = Rs*Uc; Cf = 2/Ub**2
p = np.polyfit(np.log(Reb[Rs > 300]), np.log(Rs[Rs > 300]), 1); print('Ret = %.4f Reb^%.4f' % (np.exp(p[1]), p[0]))
for R in [180, 395, 590, 1000, 5200]:
    q = channel(R, n=3000); print(R, 'Ub+', q['Ub'], 'Uc+', q['Uc'], 'Reb', 2*R*q['Ub'], 'Cf', 2/q['Ub']**2)
q = channel(1000, n=3000)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
ax[0].loglog(Reb, Rs, 'k-', label=r'$Re_\tau$ vs $Re_b=2hU_b/\nu$'); ax[0].loglog(Rec, Rs, 'r--', label=r'$Re_\tau$ vs $Re_c=hU_c/\nu$')
ax[0].loglog(Reb, np.exp(p[1])*Reb**p[0], 'b:', lw=1.4, label=r'power-law fit $%.3f\,Re_b^{%.3f}$' % (np.exp(p[1]), p[0]))
ax[0].set_xlabel(r'$Re_b$ or $Re_c$'); ax[0].set_ylabel(r'$Re_\tau$'); ax[0].legend(fontsize=8, loc='upper left')
ax[1].loglog(Reb, Cf, 'k-', label=r'$C_f=2/U_b^{+2}$'); ax[1].loglog(Reb, 0.073*Reb**-0.25, 'r--', lw=1.0, label=r'reference slope $0.073\,Re_b^{-1/4}$')
ax[1].set_xlabel(r'$Re_b=2hU_b/\nu$'); ax[1].set_ylabel(r'$C_f$'); ax[1].legend(fontsize=8)
fig.tight_layout(); save(fig, 'ch30_more_reconv', params=dict(Ret_range=[100, 2e4], model='mixing length'))
