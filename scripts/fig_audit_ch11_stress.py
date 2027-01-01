"""Audit figure: split of the exact total stress of channel flow into viscous and Reynolds parts (van Driest mixing-length model)."""
from figstyle import *
Rt = 395.; k = 0.41; A = 26.
yp = np.linspace(1e-6, Rt, 20000); eta = yp/Rt; s = 1-eta
ell = (0.14-0.08*s**2-0.06*s**4)*Rt*(1-np.exp(-yp/A)); T = 1-eta
g = 2*T/(1+np.sqrt(1+4*ell**2*T)); visc = g; reyn = T-g
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.2))
for a, x, xl in [(ax[0], eta, r'$y/\delta$'), (ax[1], yp, r'$y^+$')]:
    a.plot(x, T, 'k-', label=r'total $1-y/\delta$'); a.plot(x, reyn, 'r--', label=r"Reynolds $-\overline{u'v'}/u_\tau^2$")
    a.plot(x, visc, 'b-.', label=r'viscous $\nu\,\mathrm{d}U/\mathrm{d}y\,/u_\tau^2$'); a.set_xlabel(xl); a.set_ylabel(r'stress$/\rho u_\tau^2$')
ax[0].set_xlim(0, 1); ax[0].set_ylim(0, 1); ax[0].legend(loc='upper right', fontsize=8)
ax[1].set_xscale('log'); ax[1].set_xlim(1, Rt); ax[1].set_ylim(0, 1.02); ax[1].set_xticks([1, 10, 100, 395]); ax[1].set_xticklabels(['1', '10', '100', '395'])
fig.tight_layout()
save(fig, 'ch11_audit_stress', params=dict(script='scripts/fig_audit_ch11_stress.py', Re_tau=Rt, kappa=k, A_plus=A, model='van Driest damping x Nikuradse outer mixing length'))
i = np.argmin(abs(yp-12)); print('viscous share at y+=12', visc[i], 'reynolds', reyn[i])
