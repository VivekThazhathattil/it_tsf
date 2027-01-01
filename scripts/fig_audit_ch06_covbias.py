import numpy as np, figstyle as fs
from scipy import special
plt = fs.plt
fig, ax = plt.subplots(figsize=(5.2, 3.2))
for d, c, ls in [(5, 'k', '-'), (10, 'r', '--'), (20, 'b', '-.')]:
    N = np.arange(d+1, 2001)
    e = np.array([sum(special.digamma((n-i+1)/2) for i in range(1, d+1)) + d*np.log(2/n) for n in N])
    ax.loglog(N/d, -0.5*e/np.log(2), c+ls, label=rf'$d={d}$')
ax.set_xlabel(r'number of snapshots per mode $N/d$'); ax.set_ylabel('entropy bias magnitude (bit)')
ax.legend(); ax.set_xlim(1, 200)
fig.tight_layout(); fs.save(fig, 'ch06_audit_covbias', params=dict(d=[5, 10, 20], true_cov='identity'))
