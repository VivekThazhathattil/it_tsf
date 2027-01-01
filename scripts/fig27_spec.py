"""Ch27: OS spectra for plane Poiseuille and plane Couette (Chebyshev collocation)."""
from figstyle import *
from fig27_lib import *
# spectra
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
for a, (kind, Re, al, lim) in zip(ax, [('poiseuille', 10000, 1.0, (0.0, 1.0)), ('couette', 1000, 1.0, (-1.0, 1.0))]):
    Dk, D2k, yk, Uk, Uppk = flows(100, kind); w, V = os_eig(Re, al, Uk, Uppk, Dk, D2k, D2k@D2k)
    s = (w.real > lim[0]-0.05)&(w.real < lim[1]+0.05)&(w.imag > -1.0); a.plot(w.real[s], w.imag[s], 'k.', ms=3)
    a.axhline(0, color='r', lw=0.8, ls='--'); a.set_xlabel(r'$c_r$'); a.set_ylabel(r'$c_i$'); a.set_xlim(lim[0]-0.05, lim[1]+0.05)
    a.text(0.02, 0.9, f'{kind.capitalize()}, $Re={Re}$, $\\alpha={al}$', transform=a.transAxes)
    if kind == 'poiseuille': print('poiseuille Re=1e4 most unstable c', w[np.argmax(w.imag)])
    else: print('couette max ci', w.imag.max())
ax[0].set_ylim(-1.0, 0.05); ax[1].set_ylim(-1.0, 0.05)
save(fig, 'ch27_os_spectra', params=dict(N=100))
