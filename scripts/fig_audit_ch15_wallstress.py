import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
# schematic near-wall power laws of the modelled/true residual shear stress tau_12 (all normalised to 1 at y+=10)
y = np.logspace(-1, 1.5, 100); y0 = 10.0; A = 25.0
fig, ax = plt.subplots(figsize=(5.2, 3.4))
ax.loglog(y, (y/y0)**3, 'k-', label=r'exact residual stress, $\propto y^3$')
ax.loglog(y, (y/y0)**3, color='b', ls=(0, (1, 1)), lw=2.2, label=r'dynamic model or WALE, $\propto y^3$')
ax.loglog(y, ((1-np.exp(-y/A))/(1-np.exp(-y0/A)))**2, 'r--', label=r'Smagorinsky + van Driest damping, $\propto y^2$')
ax.loglog(y, np.ones_like(y), 'm-.', label=r'plain Smagorinsky, $\propto y^0$ ($O(1)$)')
ax.set_xlabel(r'wall distance $y^+$'); ax.set_ylabel(r'$\tau_{12}/\tau_{12}(y^+=10)$ (schematic)')
ax.set_xlim(0.1, 30); ax.set_ylim(1e-4, 30); ax.set_xticks([0.1, 1, 10, 30]); ax.set_xticklabels(['0.1', '1', '10', '30'])
ax.legend(fontsize=7.5, loc='lower right')
fs.save(fig, 'ch15_audit_wallstress', params=dict(A=A, y0=y0, note='schematic power laws, not simulation data'))
