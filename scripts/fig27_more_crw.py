"""Ch27 more: Rayleigh's broken-line shear layer U=clip(y,-1,1): two counter-propagating vorticity waves, c^2=((2a-1)^2-exp(-4a))/(4a^2)."""
from figstyle import *
from scipy.optimize import brentq
al = np.linspace(0.01, 1.0, 600); c2 = ((2*al-1)**2-np.exp(-4*al))/(4*al**2); sig = al*np.sqrt(np.maximum(-c2, 0))
an = brentq(lambda a: np.exp(-2*a)-(2*a-1), 0.55, 0.9); i = np.argmax(sig); print('alpha_n', an, 'max sigma', sig[i], 'at', al[i])
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
yy = np.linspace(-2, 2, 200); ax[0].plot(np.clip(yy, -1, 1), yy, 'k-'); ax[0].axhline(1, color='r', ls='--', lw=0.8); ax[0].axhline(-1, color='b', ls='--', lw=0.8)
ax[0].text(-0.95, 1.12, r'vorticity wave 1: $c_1=1-1/2\alpha$', fontsize=7, color='r'); ax[0].text(-0.95, -1.28, r'vorticity wave 2: $c_2=-1+1/2\alpha$', fontsize=7, color='b')
ax[0].set_xlabel(r'$U/U_0$'); ax[0].set_ylabel(r'$y/\delta$'); ax[0].set_ylim(-2, 2); ax[0].set_xlim(-1.2, 1.2)
ax[1].plot(al, sig, 'k-', label=r'$\omega_i=\alpha c_i$ (coupled)')
ax[1].plot(al[al > an], np.sqrt(np.maximum(c2[al > an], 0))/1, 'b-.', label=r'$c_r$ (neutral, $\alpha>\alpha_n$)'); ax[1].axvline(an, color='gray', lw=0.6, ls=':')
ax[1].set_ylim(0, 0.6); ax[1].set_xlabel(r'$\alpha\delta$'); ax[1].set_ylabel(r'growth rate / speed ($U_0/\delta$, $U_0$)'); ax[1].legend(fontsize=7, loc='upper right'); ax[1].text(an+0.01, 0.35, r'$\alpha_n$', fontsize=8)
fig.tight_layout(); save(fig, 'ch27_more_crw', params=dict(alpha_n=an, sigma_max=sig[i], alpha_max=al[i]))
