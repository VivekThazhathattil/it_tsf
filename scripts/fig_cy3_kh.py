"""Shear-layer (KH) scales of the cylinder wake versus Re: Prasad-Williamson frequency fit and a model N-factor."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, matplotlib.pyplot as plt
Re = np.logspace(2.3, 5, 200); St = 0.2
fr = 0.095 * Re ** 0.67
fig, ax = plt.subplots(1, 2, figsize=(8.0, 3.2)); fig.subplots_adjust(wspace=0.55)
m = (Re >= 1e3)
ax[0].loglog(Re[~m], fr[~m], 'k:', label='extrapolated'); ax[0].loglog(Re[m], fr[m], 'k-', label=r'$0.095\,Re^{0.67}$')
ax[0].plot([7000], [0.095 * 7000 ** 0.67], 'ro'); ax[0].annotate(r'$Re=7000$: %.0f' % (0.095 * 7000 ** 0.67), (7000, 0.095 * 7000 ** 0.67), (800, 90), color='r', arrowprops=dict(arrowstyle='->', color='r'))
ax[0].set_xlabel('$Re$'); ax[0].set_ylabel('$f_{SL}/f_s$'); ax[0].legend(loc='upper left')
d = 1 / np.sqrt(Re)  # vorticity thickness / D (order of magnitude, constant c=1)
N = 0.38 * 1.0 / d   # N = sigma*T = 0.19 dU/delta_w * (L/(dU/2)) = 0.38 L/delta_w, L = D
ax[1].loglog(Re, 7.07 * d, 'k-', label=r'$\lambda_{KH}/D=7.07\,\delta_\omega/D$')
ax[1].loglog(Re, 1 + 0 * Re, 'r--', label='$D$')
ax[1].set_xlabel('$Re$'); ax[1].set_ylabel(r'$\lambda_{KH}/D$'); ax[1].legend(loc='lower left')
ax2 = ax[1].twinx(); ax2.loglog(Re, N, 'b-.'); ax2.set_ylabel(r'$N=0.38\sqrt{Re}$ over $L=D$ (blue)', color='b'); ax2.tick_params(axis='y', colors='b')
fs.save(fig, 'ch27_cy_kh', params=dict(St=St, c=1, note='delta_omega=D/sqrt(Re) order of magnitude'))
print(0.095 * 7000 ** 0.67, 0.095 * 7000 ** 0.67 * St, [round(0.38 * np.sqrt(r), 1) for r in (200, 1000, 7000)], 7.07 / np.sqrt(7000), 7.07 / np.sqrt(200))
