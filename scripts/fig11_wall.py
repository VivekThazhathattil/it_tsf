from figstyle import *
from fig11_model import chan
kap, B = 0.41, 5.2
R = {180: chan(180), 395: chan(395), 5200: chan(5200)}
yp, U, G, nut = R[395]; Rt = 395; t = 1-yp/Rt; vis = G/t*1; tur = 1-vis
# 1 stress split
fig, ax = plt.subplots(1, 2, figsize=(6.6, 3.1))
ax[0].plot(yp/Rt, t, 'k-', label=r'total $\tau/\tau_w=1-y/\delta$'); ax[0].plot(yp/Rt, G, 'b--', label=r'viscous $dU^+/dy^+$'); ax[0].plot(yp/Rt, t-G, 'r-.', label=r"turbulent $-\overline{u'v'}^{+}$")
ax[0].set(xlabel=r'$y/\delta$', ylabel=r'$\tau/\tau_w$', xlim=(0, 1), ylim=(0, 1.0)); ax[0].legend(fontsize=8)
for (r_, ls) in zip([180, 395, 5200], ['-', '--', '-.']):
    y_, U_, G_, _ = R[r_]; m = (y_ > 0.5) & (y_ < 0.6*r_)
    ax[1].semilogx(y_[m], (G_/(1-y_/r_))[m], 'b'+ls if False else 'bkr'[[180, 395, 5200].index(r_)]+ls, label=rf'$Re_\tau={r_}$')
ax[1].set(xlabel=r'$y^+$', ylabel=r'viscous fraction of total stress', xlim=(0.5, 5200), ylim=(0, 1.0)); ax[1].legend(fontsize=8)
fig.tight_layout(); save(fig, 'ch11_stress_split', params=dict(model='van Driest mixing length, kappa=0.41, A+=26, Nikuradse outer cap', Re_tau=[180, 395, 5200]))
# 2 U+ with regions
yp5, U5, G5, _ = R[5200]
fig, ax = plt.subplots(figsize=(5.4, 3.4))
ax.semilogx(yp5, U5, 'r-', label=r'model, $Re_\tau=5200$'); ya = np.logspace(-1, np.log10(12), 50); ax.semilogx(ya, ya, 'k--', label=r'$U^+=y^+$')
yb = np.logspace(np.log10(8), np.log10(5200), 50); ax.semilogx(yb, np.log(yb)/kap+B, 'b-.', label=r'$U^+=\kappa^{-1}\ln y^++B$')
for a, b, c in [(0.1, 5, 'k'), (5, 30, 'c')]: ax.axvspan(a, b, color=c, alpha=0.08)
ax.axvline(30, color='gray', lw=0.6); ax.axvline(0.15*5200, color='gray', lw=0.6, ls=':')
ax.text(0.3, 26, 'viscous\nsublayer', fontsize=8); ax.text(7, 28, 'buffer', fontsize=8); ax.text(70, 28, 'log layer', fontsize=8); ax.text(1400, 28, 'outer', fontsize=8)
ax.set(xlabel=r'$y^+$', ylabel=r'$U^+$', xlim=(0.1, 5200), ylim=(0, 30)); ax.legend(loc='lower right')
fig.tight_layout(); save(fig, 'ch11_Uplus', params=dict(kappa=kap, B=B, Re_tau=5200))
# 3 inner vs outer scaling
fig, ax = plt.subplots(1, 2, figsize=(6.8, 3.1))
for r_, c, ls in zip([180, 395, 5200], 'kbr', ['-', '--', '-.']):
    y_, U_, _, _ = R[r_]; m = y_ > 0.3
    ax[0].semilogx(y_[m], U_[m], c+ls, label=rf'$Re_\tau={r_}$'); ax[1].plot(y_/r_, U_[-1]-U_, c+ls)
ax[0].set(xlabel=r'$y^+$', ylabel=r'$U^+$', xlim=(0.3, 5200), ylim=(0, 30)); ax[0].legend(fontsize=8)
ax[1].set(xlabel=r'$y/\delta$', ylabel=r'$(U_c-U)/u_\tau$', xlim=(0, 1), ylim=(0, 15))
fig.tight_layout(); save(fig, 'ch11_inner_outer', params=dict(note='model curves; inner scaling collapses near wall, defect scaling collapses outer'))
# 4 laminar vs turbulent
fig, ax = plt.subplots(figsize=(5.2, 3.3))
eta = np.linspace(0, 1, 400); ax.plot(eta, 1.5*(1-(1-eta)**2), 'k-', label='laminar (parabola)')
for r_, c, ls in zip([395, 5200], 'rb', ['-', '--']):
    y_, U_, _, _ = R[r_]; Ub = np.trapezoid(U_, y_)/r_; ax.plot(y_/r_, U_/Ub, c+ls, label=rf'turbulent model, $Re_\tau={r_}$')
ax.set(xlabel=r'$y/\delta$ (wall at 0, centreline at 1)', ylabel=r'$U/U_b$', xlim=(0, 1), ylim=(0, 1.6)); ax.legend(loc='lower right')
fig.tight_layout(); save(fig, 'ch11_lam_turb', params=dict(note='same bulk velocity'))
for r_ in R: y_, U_, _, _ = R[r_]; Ub = np.trapezoid(U_, y_)/r_; print(r_, 'Ub+', Ub, 'Uc+', U_[-1], 'Cf', 2/Ub**2, 'wall slope ratio turbulent/laminar', (1/Ub)*r_/3)
# 5 production
fig, ax = plt.subplots(1, 2, figsize=(6.6, 3.1))
for r_, c, ls in zip([395, 5200], 'rb', ['-', '--']):
    y_, U_, G_, _ = R[r_]; P = (1-y_/r_-G_)*G_; m = (y_ > 0.5) & (y_ < 0.6*r_)
    ax[0].semilogx(y_[m], P[m], c+ls, label=rf'$Re_\tau={r_}$'); ax[1].semilogx(y_[m], (y_*P)[m], c+ls)
    print(r_, 'Pmax', P.max(), 'at y+', y_[P.argmax()])
yl = np.logspace(1.5, 3.7, 20); ax[0].semilogx(yl, 1/(kap*yl), 'k:', label=r'$1/(\kappa y^+)$'); ax[1].axhline(1/kap, color='k', ls=':')
ax[0].set(xlabel=r'$y^+$', ylabel=r'$\mathcal{P}^+=\mathcal{P}\nu/u_\tau^4$', xlim=(0.5, 5200), ylim=(0, 0.3)); ax[0].legend(fontsize=8)
ax[1].set(xlabel=r'$y^+$', ylabel=r'$y^+\mathcal{P}^+$', xlim=(0.5, 5200), ylim=(0, 3)); fig.tight_layout()
save(fig, 'ch11_production', params=dict(model='mixing length', kappa=kap))
