"""Period-doubling cascade of the logistic map and the Floquet multiplier -1 picture."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, matplotlib.pyplot as plt
rs = np.linspace(2.8, 4.0, 1500); pts = []
for r in rs:
    x = 0.5
    for _ in range(600): x = r * x * (1 - x)
    for _ in range(80): x = r * x * (1 - x); pts.append((r, x))
pts = np.array(pts)
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.2), gridspec_kw=dict(width_ratios=[1.6, 1]))
ax[0].plot(pts[:, 0], pts[:, 1], 'k.', ms=0.5); ax[0].set_xlabel('$r$'); ax[0].set_ylabel('$x_n$ (after transients)')
for r0 in (3.0, 3.4495, 3.5441, 3.5644): ax[0].axvline(r0, color='r', lw=0.6, ls='--')
r = 3.3; x = 0.3; xs = []
for _ in range(400): x = r * x * (1 - x); xs.append(x)
ax[1].plot(range(30), xs[-30:], 'bo-', ms=3); ax[1].set_xlabel('iteration $n$ ($r=3.3$)'); ax[1].set_ylabel('$x_n$')
fs.save(fig, 'ch27_cy_period2', params=dict(r_range=[2.8, 4.0]))
r2 = 1 + np.sqrt(6); print('second bifurcation r=1+sqrt6 =', r2, ' 2-cycle multiplier 4+2r-r^2 =', 4 + 2 * r2 - r2 ** 2)
