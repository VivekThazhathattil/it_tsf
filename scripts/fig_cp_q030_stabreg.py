"""Absolute stability regions of Forward Euler, Backward Euler and Crank-Nicolson in the z=lambda*dt plane."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from figstyle import *
x, y = np.meshgrid(np.linspace(-4, 4, 801), np.linspace(-4, 4, 801)); z = x + 1j*y
R = {'Forward Euler': np.abs(1+z), 'Backward Euler': np.abs(1/(1-z)), 'Crank--Nicolson': np.abs((1+z/2)/(1-z/2))}
fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.6), sharey=True)
for ax, (n, r) in zip(axs, R.items()):
    ax.contourf(x, y, r, levels=[0, 1], colors=['0.82']); ax.contour(x, y, r, levels=[1], colors='k', linewidths=1.2)
    ax.axhline(0, color='0.5', lw=0.5); ax.axvline(0, color='0.5', lw=0.5)
    ax.set_title(n.replace('--', '-')); ax.set_xlabel(r'Re $z$'); ax.set_aspect('equal'); ax.set_xlim(-4, 4); ax.set_ylim(-4, 4)
axs[0].set_ylabel(r'Im $z$')
save(fig, 'ch41_cp_stabreg')
