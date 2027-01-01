"""Lorenz (1969) error cascade (dyadic model): error saturates scale by scale; time to reach the large scales."""
from fig23_common import *
n = np.arange(0, 41); ell = 2.0**(-n)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
for p, lab, c, ls in [(2/3, r'K41: $\tau(\ell)\propto\ell^{2/3}$', 'k', '-'), (1/3, r'$\tau\propto\ell^{1/3}$', 'b', '--'), (0.0, r'smooth flow: $\tau$ const', 'r', '-.')]:
    T = np.cumsum(ell**p)
    ax[0].semilogx(ell, T, color=c, ls=ls, label=lab)
    print(p, 'limit', 1/(1-2**-p) if p > 0 else None, T[[5, 10, 20, 40]])
ax[0].set_xlabel(r'scale of initial error $\ell_0/L$'); ax[0].set_ylabel(r'time to reach $L$, $T/\tau_L$'); ax[0].invert_xaxis(); ax[0].legend(fontsize=7)
ax[0].set_ylim(0, 25)
steps = np.cumsum(ell[::-1]**(2/3))            # error born at 2^-40 L: saturation time of scale 2^-40, 2^-39, ...
sc = ell[::-1]
ax[1].semilogy(np.r_[0, steps], np.r_[sc[0], sc], 'k-', drawstyle='steps-post'); ax[1].axvline(1/(1-2**(-2/3)), color='r', ls='--', label=r'$t_{\max}=2.70\,\tau_L$')
ax[1].set_xlabel(r'time $t/\tau_L$'); ax[1].set_ylabel(r'saturated scale $\ell_s/L$'); ax[1].legend(fontsize=8)
fs.save(fig, 'ch23_cascade_error', params=dict(note='analytic dyadic Lorenz-1969 model'))
