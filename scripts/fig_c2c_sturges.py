"""Number of histogram bins vs sample size for Sturges, Scott, Freedman-Diaconis (ch22), Gaussian data."""
import numpy as np, figstyle as fs
import matplotlib.pyplot as plt
rng = np.random.default_rng(3)
Ns = np.unique(np.logspace(1.5, 6, 14).astype(int)); K = {k: [] for k in ('S', 'Sc', 'FD')}
for N in Ns:
    d = rng.normal(size=N); rg = np.ptp(d); iqr = np.subtract(*np.percentile(d, [75, 25]))
    K['S'].append(np.ceil(1+np.log2(N))); K['Sc'].append(rg/(3.5*d.std()*N**(-1/3))); K['FD'].append(rg/(2*iqr*N**(-1/3)))
fig, ax = plt.subplots()
for (k, lab), ls, c in zip([('S', "Sturges $1+\\log_2N$"), ('Sc', "Scott $3.5\\sigma N^{-1/3}$"), ('FD', 'Freedman-Diaconis')], fs.LS, 'krb'):
    ax.loglog(Ns, K[k], ls, color=c, marker='o', ms=3, label=lab)
ax.set_xlabel('sample size $N$'); ax.set_ylabel('number of bins $K$'); ax.legend(loc='upper left')
fs.save(fig, 'ch22_c2_sturges', params=dict(seed=3, data='standard Gaussian'))
