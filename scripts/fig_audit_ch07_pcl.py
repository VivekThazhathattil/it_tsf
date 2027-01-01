import numpy as np, figstyle as fs
plt = fs.plt
lam_i = np.array([1., 2., 4.])
lam = np.linspace(1, 6, 1000)
Pl = np.array([np.sum(np.maximum(l-lam_i, 0)) for l in lam])
Cl = np.array([np.sum(np.where(lam_i <= l, 0.5*np.log2(l/lam_i), 0)) for l in lam])
fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 3.0))
a.plot(lam, Pl, 'r-'); b.plot(lam, Cl, 'b-')
for x in lam_i[1:]:
    a.axvline(x, color='k', ls=':', lw=.8); b.axvline(x, color='k', ls=':', lw=.8)
a.set_xlabel(r'water level $\lambda$'); a.set_ylabel(r'$P(\lambda)$ (power)')
b.set_xlabel(r'water level $\lambda$'); b.set_ylabel(r'$C(\lambda)$ (bit per use of the triple)')
a.set_xticks([1, 2, 4, 6]); b.set_xticks([1, 2, 4, 6]); a.set_yticks([0, 5, 10]); b.set_yticks([0, 1, 2, 2.5])
a.text(1.2, 7, r'slope $1$ | $2$ | $3$', fontsize=9)
fig.tight_layout()
fs.save(fig, 'ch07_audit_pcl', params=dict(noise_levels=lam_i.tolist()))
