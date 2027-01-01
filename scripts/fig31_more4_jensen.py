"""Closure problem: mean Arrhenius rate with Gaussian temperature fluctuations vs rate at mean temperature."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, matplotlib.pyplot as plt
from scipy.integrate import quad
Ta, Tm = 15000., 1200.
k = lambda T: np.exp(-Ta/T)
def mean_rate(s):
    p = lambda T: np.exp(-(T-Tm)**2/(2*s**2))/(s*np.sqrt(2*np.pi))
    return quad(lambda T: k(T)*p(T), max(Tm-5*s, 300.), Tm+5*s, limit=200)[0]
d2 = 0.5*(Ta**2/Tm**4-2*Ta/Tm**3)
print('Ta/Tm=%.1f  second-order coefficient 0.5 k\'\'/k = %.3e per K^2' % (Ta/Tm, d2))
for s in [25, 50, 100, 150]: print('sigma=%d  <k>/k(<T>)=%.3f  2nd-order estimate=%.3f' % (s, mean_rate(s)/k(Tm), 1+d2*s**2))
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.3)); T = np.linspace(700, 1800, 500)
s = 100; p = np.exp(-(T-Tm)**2/(2*s**2))/(s*np.sqrt(2*np.pi))
ax[0].plot(T, k(T)/k(Tm), 'k', label=r'$k(T)/k(\overline{T})$'); ax[0].plot(T, p/p.max(), 'r--', label=r'PDF of $T$ (scaled)'); ax[0].plot(T, k(T)*p/(k(Tm)*p.max()), 'b-.', label=r'$k\,p$ (scaled as PDF)')
ax[0].set_ylim(0, 4); ax[0].set_xlabel(r'$T$ (K)'); ax[0].set_ylabel('scaled'); ax[0].legend(loc='upper left', fontsize=8)
ss = np.linspace(2, 150, 31); ax[1].plot(ss, [mean_rate(v)/k(Tm) for v in ss], 'k', label='exact (quadrature)'); ax[1].plot(ss, 1+d2*ss**2, 'r--', label='second-order Taylor'); ax[1].set_ylim(1, 2.6)
ax[1].set_xlabel(r'rms temperature fluctuation $\sigma_T$ (K)'); ax[1].set_ylabel(r'$\overline{k(T)}/k(\overline{T})$'); ax[1].legend(loc='upper left')
fig.tight_layout(); fs.save(fig, 'ch31_more4_jensen', source_data=['analytic + quadrature'], params=dict(Ta=Ta, Tmean=Tm))
