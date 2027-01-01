"""PI1#1: stationary does not mean memoryless. White vs AR(1) noise of equal variance; rate numbers."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
from scipy.optimize import brentq
rng = np.random.default_rng(1); phi = 0.9; N = 300
w = rng.standard_normal(N + 200)
z = np.zeros(N + 200)
for t in range(1, N + 200): z[t] = phi * z[t-1] + np.sqrt(1 - phi**2) * w[t]
z = z[200:]; white = rng.standard_normal(N)
# sample ACF from a long record
M = 200000; ww = rng.standard_normal(M); zz = np.zeros(M)
for t in range(1, M): zz[t] = phi * zz[t-1] + np.sqrt(1 - phi**2) * ww[t]
lags = np.arange(0, 31)
acf = np.array([np.mean(zz[:M-k] * zz[k:]) / np.mean(zz * zz) for k in lags])
# rates: PSD of AR(1), unit variance, power P=1
f = np.linspace(-0.5, 0.5, 200001); S = (1 - phi**2) / np.abs(1 - phi * np.exp(-2j * np.pi * f))**2
P = 1.0
flat = np.trapezoid(0.5 * np.log2(1 + P / S), f)
g = lambda nu: np.trapezoid(np.maximum(nu - S, 0), f) - P
nu = brentq(g, 1e-3, 100); wf = np.trapezoid(0.5 * np.log2(np.maximum(nu / S, 1)), f)
print('white-equivalent', 0.5 * np.log2(1 + P), 'flat input', flat, 'waterfilling', wf, 'nu', nu)
print('Neff for N=10000', 10000 * (1 - phi) / (1 + phi), 'lag where phi^k<0.1', np.log(0.1) / np.log(phi), 'phi^22', phi**22, 'phi^44', phi**44)
print('sample acf lag1,5,10', acf[1], acf[5], acf[10])
fig, ax = plt.subplots(1, 2, figsize=(7.4, 2.9))
t = np.arange(N)
ax[0].plot(t[:150], white[:150], 'b-', lw=0.9, label='white noise')
ax[0].plot(t[:150], z[:150], 'r-', lw=1.2, label=r'AR(1), $\phi=0.9$')
ax[0].set_xlabel('time index $t$'); ax[0].set_ylabel('noise $Z_t$ (unit variance)'); ax[0].legend(loc='upper right', ncol=2, fontsize=8); ax[0].set_ylim(-4.2, 5)
ax[1].plot(lags, phi**lags, 'k-', label=r'theory $\phi^{k}$')
ax[1].plot(lags, acf, 'ro', ms=3.5, mfc='none', label='simulated ($2\\times10^5$ samples)')
ax[1].plot(lags, np.r_[1, np.zeros(30)], 'bs', ms=3.5, mfc='none', label='white noise')
ax[1].set_xlabel('lag $k$'); ax[1].set_ylabel(r'autocorrelation $\rho(k)$'); ax[1].legend(loc='upper right', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch23_pi_memory', params=dict(phi=phi, seed=1, N=N))
