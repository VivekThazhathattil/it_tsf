"""Redundancy of an oversampled correlated signal: MI between consecutive samples of an OU (AR1) signal."""
from fig23_common import *
x = np.logspace(-2, 1, 200); rho = np.exp(-x); I = -0.5*np.log2(1-rho**2)
fig, ax = plt.subplots(figsize=(4.6, 3.1))
ax.loglog(x, I, 'k-', label=r'$I(X_n;X_{n+1})=-\frac{1}{2}\log_2(1-\rho^2)$')
ax.axhline(2.047, color='r', ls='--', label=r'marginal entropy, $\Delta=\sigma$: 2.05 bit')
ax.set_xlabel(r'sampling interval over correlation time, $\Delta t/T$'); ax.set_ylabel('bits per sample'); ax.legend(fontsize=7, loc='lower left')
fs.save(fig, 'ch23_ar1')
