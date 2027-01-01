"""Ch29 more: scale separation in isotropic turbulence from Re_lambda: L/eta, L/lambda, lambda/eta (eps=C_eps u^3/L, eps=15 nu u^2/lambda^2)."""
from figstyle import *
Ce = 0.5; Rl = np.logspace(1, 4, 200)
ReL = Ce*Rl**2/15            # Re_lambda^2 = 15 Re_L / C_eps
L_eta = Ce**0.25*ReL**0.75; lam_eta = 15**0.25*Rl**0.5; L_lam = L_eta/lam_eta
fig, ax = plt.subplots(figsize=(5.0, 3.3)); ax = [ax]
ax[0].loglog(Rl, L_eta, 'k-', label=r'$L/\eta$'); ax[0].loglog(Rl, L_lam, 'r--', label=r'$L/\lambda$'); ax[0].loglog(Rl, lam_eta, 'b-.', label=r'$\lambda/\eta$')
ax[0].loglog(Rl, ReL, 'c:', label=r'$\mathrm{Re}_L=u^\prime L/\nu$')
for n, r in [('wind-tunnel grid', 60), ('large DNS', 400), ('atmosphere', 5000)]:
    ax[0].axvline(r, color='gray', lw=0.5, ls=':')
ax[0].set_xlabel(r'$\mathrm{Re}_\lambda=u^\prime\lambda/\nu$'); ax[0].set_ylabel('ratio of scales'); ax[0].legend(fontsize=7, loc='upper left'); ax[0].set_ylim(1, 1e8)
fig.tight_layout(); save(fig, 'ch29_more_scales', params=dict(C_eps=Ce))
for r in (60, 400, 5000): i = np.argmin(abs(Rl-r)); print(r, ReL[i], L_eta[i], lam_eta[i], L_lam[i], 0)
