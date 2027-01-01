from figstyle import *
d = np.logspace(-9, -1, 200)
fig, ax = plt.subplots(figsize=(4.6, 3.1))
for D, c, ls in [(0.265, 'k', '-'), (0.05, 'r', '--'), (0.01, 'b', '-.')]:
    ax.loglog(d, (1-2*d)*np.log2((1-d)/d)/D, color=c, ls=ls, label=r'$D=%g$ bit/sample' % D)
ax.set_xlabel(r'target error probability $\delta$'); ax.set_ylabel(r'minimum number of samples $T$'); ax.legend()
for dd in (1e-3, 1e-6): ax.plot(dd, (1-2*dd)*np.log2((1-dd)/dd)/0.265, 'ko', ms=4)
print([(1-2*dd)*np.log2((1-dd)/dd)/0.265 for dd in (1e-3, 1e-6)])
fig.tight_layout(); save(fig, 'ch03_tbound')
