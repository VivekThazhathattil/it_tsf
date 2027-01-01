"""Fitted von Karman constant from U+ vs ln y+ over different windows: Spalding(kappa=0.41,B=5.0)+Coles wake (Pi=0.5), Re_tau=1000; with and without 1% noise."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, matplotlib.pyplot as plt
from scipy.optimize import brentq
kap, Bc, Pi, Re = 0.41, 5.0, 0.5, 1000.
def yp(U): ku = kap*U; return U + np.exp(-kap*Bc)*(np.exp(ku)-1-ku-ku**2/2-ku**3/6)
def Up(y): return np.array([brentq(lambda u: yp(u)-v, 0, 40) for v in np.atleast_1d(y)]) + 2*Pi/kap*np.sin(np.pi*np.atleast_1d(y)/Re/2)**2
rng = np.random.default_rng(1)
y = np.logspace(np.log10(5), np.log10(Re), 60); U = Up(y)
wins = [(30, 100), (30, 200), (50, 300), (100, 300), (100, 500), (200, 600)]
out = []
for a, b in wins:
    m = (y >= a) & (y <= b); p = np.polyfit(np.log(y[m]), U[m], 1); k0 = 1/p[0]
    ks = [1/np.polyfit(np.log(y[m]), U[m]*(1+0.01*rng.standard_normal(m.sum())), 1)[0] for _ in range(400)]
    out.append((a, b, m.sum(), k0, np.mean(ks), np.std(ks)))
    print('%d-%d n=%d kappa=%.3f noisy mean=%.3f sd=%.3f' % out[-1])
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.3))
Xi = np.gradient(U, np.log(y)); ax[0].semilogx(y, Xi, 'k', label=r'$y^+\mathrm{d}U^+/\mathrm{d}y^+$'); ax[0].axhline(1/kap, color='r', ls='--', label=r'$1/\kappa=%.2f$' % (1/kap))
ax[0].set_xlabel(r'$y^+$'); ax[0].set_ylabel(r'$\Xi=y^+\mathrm{d}U^+/\mathrm{d}y^+$'); ax[0].set_ylim(2, 7.5); ax[0].legend(loc='upper center', fontsize=8)
x = np.arange(len(wins)); ax[1].errorbar(x, [o[4] for o in out], yerr=[2*o[5] for o in out], fmt='bs', capsize=3, label=r'1\% noise, mean $\pm2\sigma$')
ax[1].plot(x, [o[3] for o in out], 'ko', label='noise-free fit'); ax[1].axhline(kap, color='r', ls='--', label=r'true $\kappa=0.41$')
ax[1].set_xticks(x); ax[1].set_xticklabels(['%d-%d' % (a, b) for a, b, *_ in out], fontsize=8); ax[1].set_xlabel(r'fit window in $y^+$'); ax[1].set_ylabel(r'fitted $\kappa$'); ax[1].set_ylim(0.2, 0.46); ax[1].legend(loc='lower left', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch30_more4_kfit', source_data=['analytic Spalding+Coles, Monte Carlo seed 1'], params=dict(kappa=kap, B=Bc, Pi=Pi, Re_tau=Re))
