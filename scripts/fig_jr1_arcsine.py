"""Journal page 1: histogram of sin(X), X uniform, vs arcsine density. Run: python scripts/fig_jr1_arcsine.py"""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
rng = np.random.default_rng(1); x = rng.uniform(0, 2*np.pi, 10**6); y = np.sin(x)
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.1))
t = np.linspace(0, 2*np.pi, 400); ax[0].plot(t, np.sin(t), 'k-')
for yy in (0.0, 0.9): ax[0].axhline(yy, color='r', ls='--' if yy == 0 else ':', lw=1)
ax[0].set_xlabel('$x$'); ax[0].set_ylabel('$\\sin x$'); ax[0].set_xticks([0, np.pi, 2*np.pi]); ax[0].set_xticklabels(['0', '$\\pi$', '$2\\pi$'])
ax[1].hist(y, bins=50, range=(-1, 1), density=True, color='0.8', edgecolor='k', label='histogram, $10^6$ samples')
g = np.linspace(-0.995, 0.995, 400); ax[1].plot(g, 1/(np.pi*np.sqrt(1-g**2)), 'r-', label='$1/(\\pi\\sqrt{1-y^2})$')
ax[1].plot([-1, 1], [0.5, 0.5], 'b--', label='uniform on $[-1,1]$')
ax[1].set_ylim(0, 2.2); ax[1].set_xlabel('$y=\\sin x$'); ax[1].set_ylabel('density'); ax[1].legend(loc='upper center', fontsize=7)
fig.tight_layout(); fs.save(fig, 'ch20_jr_arcsine', params=dict(n=10**6, seed=1))
P = lambda a: (2/np.pi)*np.arcsin(a)
print('P(|Y|<0.1) sim', np.mean(abs(y) < 0.1), 'theory', P(0.1)); print('P(|Y|>0.9) sim', np.mean(abs(y) > 0.9), 'theory', 1-P(0.9))
print('mean', y.mean(), 'var', y.var(), 'h bits', np.log2(np.pi/2))
