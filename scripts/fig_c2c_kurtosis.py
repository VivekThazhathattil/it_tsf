"""Unit-variance PDFs with different excess kurtosis (ch20). Analytic."""
import numpy as np, figstyle as fs
from scipy import stats
fig, ax = plt = None, None
import matplotlib.pyplot as plt
fig, ax = plt.subplots()
x = np.linspace(-6, 6, 2401)
s3 = np.sqrt(3)
curves = [('uniform, $\\gamma_2=-1.2$', np.where(np.abs(x) <= s3, 1/(2*s3), np.nan)),
          ('Gaussian, $\\gamma_2=0$', stats.norm.pdf(x)),
          ('Laplace, $\\gamma_2=3$', stats.laplace.pdf(x, scale=1/np.sqrt(2))),
          ('Student $t_5$, $\\gamma_2=6$', stats.t.pdf(x*np.sqrt(5/3), 5)*np.sqrt(5/3))]
for (lab, y), ls, c in zip(curves, fs.LS, 'kbrm'):
    ax.semilogy(x, y, ls, color=c, label=lab)
ax.set_xlim(-6, 6); ax.set_ylim(1e-6, 1)
ax.set_xlabel('$(X-\\mu)/\\sigma$'); ax.set_ylabel('probability density')
ax.legend(loc='lower center')
fs.save(fig, 'ch20_c2_kurtosis', params=dict(note='unit variance, t5 rescaled by sqrt(3/5)'))
