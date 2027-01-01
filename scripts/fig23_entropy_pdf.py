"""Differential and quantised entropy of unit-variance Gaussian, Laplace and Student-t(5) signals."""
from fig23_common import *
from scipy import stats
dists = {'Gaussian': stats.norm(), 'Laplace': stats.laplace(scale=1/np.sqrt(2)), r'Student-$t_5$': stats.t(5, scale=np.sqrt(3/5))}
for k, d in dists.items(): print(k, 'var', d.var(), 'h bits', d.entropy()/np.log(2), 'kurt', d.stats('k'))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0)); x = np.linspace(-8, 8, 1000)
for (k, d), c, ls in zip(dists.items(), 'krb', fs.LS):
    ax[0].semilogy(x, d.pdf(x), color=c, ls=ls, label='%s, $h=%.2f$ bit' % (k, d.entropy()/np.log(2)))
    D = 2.0**-np.arange(-1, 6, 0.25); H = []
    for dl in D:
        e = np.arange(-60, 60+dl, dl); p = np.diff(d.cdf(e)); p = p[p > 0]; H.append(-(p*np.log2(p)).sum())
    ax[1].semilogx(D, H, color=c, ls=ls)
ax[0].set_ylim(1e-6, 1); ax[0].set_xlabel(r"$u'/\sigma$"); ax[0].set_ylabel('PDF'); ax[0].legend(fontsize=7, loc='lower center')
ax[1].semilogx(D, 2.047-np.log2(D), 'k:', lw=0.8); ax[1].invert_xaxis(); ax[1].set_xlabel(r'bin width $\Delta/\sigma$'); ax[1].set_ylabel('discrete entropy $H$ (bits)'); ax[1].set_ylim(0, 9)
fs.save(fig, 'ch23_entropy_pdf')
