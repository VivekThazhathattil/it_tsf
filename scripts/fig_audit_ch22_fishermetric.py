"""Audit figure for ch22 Q15: Fisher geometry of the Gaussian family in the (mu/sqrt2, sigma) half-plane."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
from figstyle import plt, LS
fig, ax = plt.subplots(figsize=(4.6, 4.0))
r2 = np.sqrt(2)
A, B, C = (0, 1), (1 / r2, 1), (0, 2)          # N(0,1), N(1,1), N(0,2) as (mu/sqrt2, sigma)
ax.axhline(0, color='0.5', lw=0.8)
# circle of constant Fisher distance sqrt2*ln2 = 0.980 from A (hyperbolic radius ln2: centre sigma=cosh(ln2), radius sinh(ln2))
th = np.linspace(0, 2 * np.pi, 400)
ax.plot(0.75 * np.cos(th), 1.25 + 0.75 * np.sin(th), 'c:', label=r'points at distance $0.98$ from $\mathcal{N}(0,1)$')
# geodesic A-C (vertical line) and A-B (circle centred on sigma=0)
ax.plot([0, 0], [1, 2], 'k-', label='geodesic (shortest path)')
x0 = B[0] / 2; R = np.hypot(x0, 1); t = np.linspace(np.arctan2(1, -x0), np.arctan2(1, B[0] - x0), 100)
ax.plot(x0 + R * np.cos(t), R * np.sin(t), 'k-')
ax.plot([0, B[0]], [1, 1], 'r--', label='straight path in $(\\mu,\\sigma)$')
for P, lab, dx, dy in ((A, r'$\mathcal{N}(0,1)$', -0.05, -0.12), (B, r'$\mathcal{N}(1,1)$', 0.03, -0.12), (C, r'$\mathcal{N}(0,2)$', 0.05, 0.03)):
    ax.plot(*P, 'ko', ms=4); ax.text(P[0] + dx, P[1] + dy, lab, fontsize=8, ha='right' if dx < 0 else 'left')
ax.set_aspect('equal'); ax.set_xlim(-1, 1.4); ax.set_ylim(0, 3.0)
ax.set_xlabel(r'$\mu/\sqrt{2}$'); ax.set_ylabel(r'standard deviation $\sigma$'); ax.legend(loc='upper right', fontsize=7)
fs.save(fig, 'ch22_audit_fishermetric', params=dict(points=['N(0,1)', 'N(1,1)', 'N(0,2)'], distance=float(r2 * np.log(2))))
print('ok', r2 * np.log(2), np.hypot(B[0], 1.25 - 1))
