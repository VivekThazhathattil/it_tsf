"""Matching pennies: simultaneous gradient ascent cycles, optimistic ascent converges (ml7, ch34)."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(__file__)); import figstyle as fs
import matplotlib.pyplot as plt
A = np.array([[1, -1], [-1, 1.0]]); eta = 0.05; v = np.array([1, -1])
def grads(x, y): return (A@np.array([y, 1-y]))@v, -(np.array([x, 1-x])@A)@v
def run(opt, T=1500, start=(0.6, 0.5)):
    x, y = start; gp = (0.0, 0.0); tr = [(x, y)]
    for t in range(T):
        gx, gy = grads(x, y); ux, uy = (2*gx-gp[0], 2*gy-gp[1]) if opt else (gx, gy); gp = (gx, gy)
        x = np.clip(x+eta*ux, 0, 1); y = np.clip(y+eta*uy, 0, 1); tr.append((x, y))
    return np.array(tr)
a, b = run(False), run(True)
fig, ax = plt.subplots(figsize=(3.6, 3.4))
ax.plot(*a.T, 'k-', lw=0.9, label='simultaneous ascent'); ax.plot(*b.T, 'r--', label='optimistic ascent'); ax.plot(*a.mean(0), 'bs', ms=5, label='time average of the first')
ax.plot(0.5, 0.5, 'm*', ms=9, label='Nash $(\\frac{1}{2},\\frac{1}{2})$'); ax.plot(0.6, 0.5, 'ko', ms=4)
ax.set_xlabel('$x=P(\\mathrm{heads})$, player 1'); ax.set_ylabel('$y=P(\\mathrm{heads})$, player 2'); ax.set_xlim(-0.03, 1.03); ax.set_ylim(-0.03, 1.03); ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.22), ncol=2, fontsize=7)
print('final simultaneous', a[-1], 'optimistic', b[-1], 'time average', a.mean(0))
fs.save(fig, 'ch34_ml_marl', params=dict(eta=eta, T=1500))
