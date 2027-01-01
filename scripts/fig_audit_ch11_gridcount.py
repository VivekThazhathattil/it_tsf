"""Audit fix: grid-count figure with the legend matching the formula (first cell centre y1+=1, not 0.5)."""
from figstyle import *
fig, ax = plt.subplots(figsize=(5.0, 3.2)); Rt = np.logspace(2, 4.5, 60)
def nstretch(Rt, y1=1.0, g=1.1): return np.log(1+(g-1)*Rt/(2*y1))/np.log(g)  # first cell centre y1+, growth g
ax.loglog(Rt, Rt/1.0, 'k-', label=r'uniform, $\Delta y^+=1$'); ax.loglog(Rt, nstretch(Rt), 'r--', label=r'stretched, ratio 1.1, $y_1^+=1$')
ax.loglog(Rt, nstretch(Rt, 15, 1.1), 'b-.', label=r'wall-function type, $y_1^+=15$')
ax.set(xlabel=r'$Re_\tau$', ylabel=r'cells across the half-height'); ax.legend(fontsize=8)
fig.tight_layout(); save(fig, 'ch11_gridcount', params=dict(script='scripts/fig_audit_ch11_gridcount.py', note='N=ln(1+(g-1)Re_tau/(2 y1+))/ln g', y1=[1,15], g=1.1))
print(nstretch(5200), nstretch(5200,15))
