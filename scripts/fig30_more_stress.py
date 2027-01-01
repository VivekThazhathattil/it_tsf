"""ch30 more: (1) total stress balance, (2) eddy viscosity extracted from a mean profile, (3) production and Kolmogorov scale."""
from figstyle import *
from fig30_more_model import *
# (1) stress balance
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
for a, R, lg in [(ax[0], 180, False), (ax[1], 1000, True)]:
    m = channel(R); yp = m['yp']; vis = m['S']; rey = m['nut']*m['S']; tot = 1-m['eta']
    pl = a.semilogx if lg else a.plot
    pl(yp, vis, 'r--', label=r'viscous $\mathrm{d}U^+/\mathrm{d}y^+$'); pl(yp, rey, 'b-.', label=r'Reynolds $-\overline{u'+"'v'"+r'}^+$'); pl(yp, tot, 'k-', label=r'total $1-y/h$')
    pl(yp, vis+rey, 'g:', lw=2.0, label='sum')
    ic = np.argmin(abs(vis-rey)[:np.searchsorted(yp, 0.3*R)]); print('Re_tau', R, 'crossing y+', yp[ic], 'stress', vis[ic], 'rey at y+=5,30:', np.interp([5, 30], yp, rey))
    a.axvline(yp[ic], color='gray', lw=0.6, ls=':'); a.set_xlabel(r'$y^+$'); a.set_ylabel('stress / $\\tau_w$'); a.set_ylim(0, 1.05)
    a.text(*((0.55, 0.85) if not lg else (0.05, 0.08)), r'$Re_\tau=%d$' % R, transform=a.transAxes, fontsize=9)
    if lg: a.set_xlim(1, R)
h_, l_ = ax[0].get_legend_handles_labels(); fig.tight_layout(rect=(0, 0, 1, 0.9)); fig.legend(h_, l_, loc='upper center', ncol=4, fontsize=8); save(fig, 'ch30_more_stress', params=dict(Ret=[180, 1000], model='mixing length'))
# (2) eddy viscosity from a mean profile (Musker as data, Re_tau=1000) and model profiles
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
Rt = 1000; y = np.geomspace(1, 0.2*Rt, 400); h = 1e-4; S = (musker(y+h)-musker(y-h))/(2*h)
nut = (1-y/Rt)/S-1; ax[0].semilogx(y, nut/y, 'k-', label=r'$\nu_t^+/y^+$ from $U^+_{\rm Musker}$'); ax[0].semilogx(y, 0.41*(1-y/Rt), 'r--', lw=0.9, label=r'$\kappa(1-y/h)$')
ax[0].set_ylim(0, 0.6)
ax[0].set_xlabel(r'$y^+$'); ax[0].set_ylabel(r'$\nu_t^+/y^+$'); ax[0].legend(loc='lower right', fontsize=8)
print('nut/y at y+=10,30,100,200', np.interp([10, 30, 100, 200], y, nut/y))
for R, c, ls in [(180, 'k', '-'), (1000, 'r', '--'), (5200, 'b', '-.')]:
    m = channel(R); ax[1].plot(m['eta'], m['nut']/R, c+ls[0:2] if len(ls) <= 2 else c+ls, label=r'$Re_\tau=%d$' % R)
e = np.linspace(0, 1, 100); ax[1].plot(e, 0.41*e*(1-e), 'g:', lw=1.8, label=r'$\kappa\eta(1-\eta)$')
ax[1].set_xlabel(r'$\eta=y/h$'); ax[1].set_ylabel(r'$\nu_t/(u_\tau h)$'); ax[1].legend(fontsize=8); fig.tight_layout()
save(fig, 'ch30_more_eddyvisc', params=dict(Ret=[180, 1000, 5200]))
# (3) production and Kolmogorov scale
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
for R, c, ls in [(1000, 'k', '-'), (5200, 'r', '--')]:
    m = channel(R); yp = m['yp']; P = m['nut']*m['S']**2
    ax[0].semilogx(yp, yp*P, c+ls, label=r'$Re_\tau=%d$' % R); i = np.argmax(P); print('Pmax', P[i], 'at y+', yp[i], 'y+P at 100,300', np.interp([100, 300], yp, yp*P))
    k = (yp > 30) & (m['eta'] < 0.5); ax[1].semilogx(yp[k], P[k]**-0.25, c+ls, label=r'$Re_\tau=%d$' % R)
    print('eta+ at y+=100,1000', np.interp([100, 1000], yp[k], P[k]**-0.25))
yy = np.geomspace(30, 5200, 50); ax[0].axhline(1/0.41, color='b', ls=':', lw=1.0); ax[0].text(1.2, 2.5, r'$1/\kappa$', color='b', fontsize=8)
ax[1].semilogx(yy, (0.41*yy)**0.25, 'b:', lw=1.4, label=r'$(\kappa y^+)^{1/4}$')
ax[0].set_xlabel(r'$y^+$'); ax[0].set_ylabel(r'$y^+\,\mathcal{P}^+$'); ax[0].legend(fontsize=8, loc='upper left'); ax[0].set_xlim(1, 5200)
ax[1].set_xlabel(r'$y^+$'); ax[1].set_ylabel(r'$\eta^+=\eta u_\tau/\nu$ (with $\varepsilon\approx\mathcal{P}$)'); ax[1].legend(fontsize=8)
fig.tight_layout(); save(fig, 'ch30_more_prodeta', params=dict(Ret=[1000, 5200]))
