import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
eps = 0.05; x = np.linspace(0, 1, 2000)
ex = (np.exp(-x)-np.exp(-x/eps))/(np.exp(-1)-np.exp(-1/eps)); outer = np.exp(1-x); inner = np.e*(1-np.exp(-x/eps)); comp = outer-np.e*np.exp(-x/eps)
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.3))
ax[0].plot(x, ex, 'k-', lw=2, label='exact'); ax[0].plot(x, outer, 'r--', label=r'outer $e^{1-x}$'); ax[0].plot(x, inner, 'b-.', label=r'inner $e(1-e^{-x/\varepsilon})$'); ax[0].plot(x, comp, 'c:', lw=2, label='composite')
ax[0].set_xlabel('$x$'); ax[0].set_ylabel('$y$'); ax[0].set_ylim(-0.1, 3); ax[0].legend(fontsize=8, loc='upper right')
ax[1].semilogx(x[1:], ex[1:], 'k-', lw=2); ax[1].semilogx(x[1:], outer[1:], 'r--'); ax[1].semilogx(x[1:], inner[1:], 'b-.'); ax[1].axvspan(eps, 6*eps, color='0.9'); ax[1].text(0.06, 0.3, 'overlap', fontsize=8)
ax[1].set_xlabel('$x$ (log scale)'); ax[1].set_ylabel('$y$'); ax[1].set_ylim(-0.1, 3); ax[1].set_xlim(1e-3, 1)
fig.tight_layout(); fs.save(fig, 'ch26_matching', params=dict(eps=eps))
print(np.max(np.abs(ex-comp)))
