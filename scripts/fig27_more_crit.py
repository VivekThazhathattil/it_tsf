"""Ch27 more: critical layer and Kelvin's cat's eyes: Stuart vortices psi=ln(cosh y + rho cos x) and the neutral mode phi=sech y of the tanh shear layer."""
from figstyle import *
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.1), gridspec_kw=dict(width_ratios=[1.5, 1]))
x = np.linspace(-np.pi, 3*np.pi, 500); y = np.linspace(-2, 2, 300); X, Y = np.meshgrid(x, y)
rho = 0.5; psi = np.log(np.cosh(Y)+rho*np.cos(X))
ax[0].contour(X/np.pi, Y, psi, levels=np.linspace(psi.min(), psi.max(), 26), colors='k', linewidths=0.6)
ax[0].contour(X/np.pi, Y, psi, levels=[np.log(1+rho)], colors='r', linewidths=1.4, linestyles='--')
ax[0].axhline(0, color='b', lw=0.8, ls=':'); ax[0].text(-0.95, 0.12, r'critical layer $y_c$ ($U=c$)', color='b', fontsize=8)
ax[0].set_xlabel(r'$\alpha x/\pi$'); ax[0].set_ylabel(r'$y/\delta$'); ax[0].set_aspect(0.5)
yy = np.linspace(-3, 3, 400)
ax[1].plot(np.tanh(yy), yy, 'k-', label=r'$U=\tanh y$'); ax[1].plot(1/np.cosh(yy), yy, 'r--', label=r'$|\hat\phi|=\mathrm{sech}\,y$')
ax[1].plot(abs(np.tanh(yy)/np.cosh(yy))*2, yy, 'b-.', label=r'$2|\hat u|=2|\phi^\prime|$'); ax[1].axhline(0, color='gray', lw=0.6, ls=':')
ax[1].set_xlabel('profile / mode amplitude'); ax[1].set_ylabel(r'$y/\delta$'); ax[1].legend(fontsize=7, loc='upper left')
fig.tight_layout(); save(fig, 'ch27_more_crit', params=dict(rho=rho))
