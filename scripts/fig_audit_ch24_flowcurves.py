"""Flow curves tau(gamma_dot) of Newtonian, power-law (n=0.5, 1.5) and Bingham fluids (nondimensional: mu=K=1)."""
import numpy as np, figstyle as fs
from figstyle import plt
g = np.linspace(0, 2, 400); ty, mup = 0.5, 0.8
fig, ax = plt.subplots()
ax.plot(g, g, 'k-', label='Newtonian, $n=1$'); ax.plot(g, g**0.5, 'r--', label='shear-thinning, $n=0.5$')
ax.plot(g, g**1.5, 'b-.', label='shear-thickening, $n=1.5$')
gb = g[g > 0]; ax.plot(gb, ty+mup*gb, 'c:', label=r'Bingham, $\tau_y=0.5$'); ax.plot([0, 0], [0, ty], 'c:')
ax.set_xlabel(r'shear rate $\dot\gamma/\dot\gamma_0$'); ax.set_ylabel(r'shear stress $\tau/\tau_0$')
ax.set_xlim(0, 2); ax.set_ylim(0, 2); ax.set_xticks([0, 1, 2]); ax.set_yticks([0, 0.5, 1, 2]); ax.legend(loc='upper left')
fs.save(fig, 'ch24_flowcurves', params=dict(mu=1, K=1, n=[0.5, 1, 1.5], tau_y=ty, mu_p=mup))
