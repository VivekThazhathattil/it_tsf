import numpy as np, figstyle as fs
plt = fs.plt; LS = fs.LS
r = np.linspace(0, 1, 1000)
fig, ax = plt.subplots(figsize=(5.2, 3.2))
for n, c, ls in [(2, 'k', LS[0]), (10, 'r', LS[1]), (100, 'b', LS[2]), (1000, 'm', LS[3])]:
    ax.plot(r, r**n, c, ls=ls, label=rf'$n={n}$')
ax.axhline(0.01, color='0.5', lw=0.6)
ax.set_xlabel(r'radius $r$ (unit ball)'); ax.set_ylabel(r'fraction of volume inside $r$, $r^n$')
ax.legend(loc='upper left'); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
fig.tight_layout(); fs.save(fig, 'ch06_audit_shell', params=dict(n=[2, 10, 100, 1000]))
