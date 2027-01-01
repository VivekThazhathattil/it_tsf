"""Ch28 more: spin-down of a cylinder of fluid by Ekman suction: time scale H/(2 sqrt(nu Omega)) versus viscous diffusion time H^2/nu."""
from figstyle import *
nu = 1e-6; H = 0.05; R = 0.04; Om = 2.0
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0)); t = np.linspace(0, 120, 300); tE = H/(2*np.sqrt(nu*Om)); tD = 0
ax[0].plot(t, np.exp(-t/tE), 'k-', label=fr'Ekman pumping, $\tau_E={tE:.1f}$ s'); ax[0].plot(t, np.exp(-t/(R**2/nu)), 'r--', label=fr'diffusion alone, $\tau_\nu={R**2/nu:.0f}$ s')
ax[0].set_xlabel(r'time $t$ (s)'); ax[0].set_ylabel(r'$\zeta(t)/\zeta(0)$'); ax[0].legend(fontsize=7, loc='center right')
Om_ = np.logspace(-1, 2, 100); ax[1].loglog(Om_, H/(2*np.sqrt(nu*Om_)), 'k-', label=r'Ekman time $H/(2\sqrt{\nu\Omega})$'); ax[1].loglog(Om_, R**2/nu+0*Om_, 'r--', label=r'diffusion time $R^2/\nu$')
ax[1].set_xlabel(r'rotation rate $\Omega$ (rad/s)'); ax[1].set_ylabel('spin-down time (s)'); ax[1].legend(fontsize=7)
fig.tight_layout(); save(fig, 'ch28_more_spinup', params=dict(nu=nu, H=H, R=R, Omega=Om)); print(tE, R**2/nu)
