"""wk3 item 28 (and numbers for 27): noise amplifier (stable/convective) versus self-excited oscillator (unstable/global) as communication channels. Euler-Maruyama simulation of a Stuart-Landau mode driven by a weak white forcing and observed with measurement noise; Gaussian information rate from the coherence."""
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
from scipy.signal import coherence
rng = np.random.default_rng(3); dt = 0.05; n = 2**19; w0 = 1.0; q = 0.05; mn = 0.05
def sim(sg):
    f = (rng.normal(size=n) + 1j*rng.normal(size=n))*q/np.sqrt(dt)/np.sqrt(2); z = np.zeros(n, complex); z[0] = 0.3 if sg > 0 else 0
    for i in range(n - 1): zi = z[i]; z[i+1] = zi + dt*((sg + 1j*w0)*zi - abs(zi)**2*zi + f[i])
    return f, z + (rng.normal(size=n) + 1j*rng.normal(size=n))*mn/np.sqrt(2)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2)); rates = {}
for sg, c, ls in [(-0.5, 'k', '-'), (-0.1, 'r', '--'), (-0.02, 'b', '-.'), (0.1, 'c', ':')]:
    f, z = sim(sg); fr, g = coherence(f.real, z.real, fs=1/dt, nperseg=4096); m = (fr > 0.05) & (fr < 0.30)
    rate = -np.trapezoid(np.log2(1 - np.minimum(g, 0.999999)[m]), fr[m]); mn_ = (2*np.pi*fr > 0.9) & (2*np.pi*fr < 1.1); rates[sg] = (rate, -np.trapezoid(np.log2(1 - np.minimum(g, 0.999999)[mn_]), fr[mn_]), g[mn_].mean())
    ax[0].plot(2*np.pi*fr, g, color=c, ls=ls, label=r'$\sigma=%g$' % sg)
ax[0].set_xlim(0.6, 1.4); ax[0].set_xlabel(r'$\omega/\omega_0$'); ax[0].set_ylabel(r'coherence $\gamma^2(\omega)$'); ax[0].legend(fontsize=8)
sgs = np.array([-0.5, -0.2, -0.1, -0.05, -0.02, -0.01, -0.005, -0.002]); S = 1.0; N0 = 0.01; w = np.linspace(-3, 3, 20001)
Cap = [np.trapezoid(0.5*np.log2(1 + S/(w**2 + s**2)/N0), w)/(2*np.pi) for s in sgs]; gpk = 1/np.abs(sgs)
ax[1].semilogx(np.abs(sgs), Cap, 'ko-', label='capacity (bit per unit time)'); ax2 = ax[1].twinx(); ax2.loglog(np.abs(sgs), gpk, 'r--s', label='peak amplitude gain $1/|\\sigma|$'); ax2.set_ylabel('peak amplitude gain', color='r')
ax[1].set_xlabel(r'decay rate $|\sigma|$'); ax[1].set_ylabel('capacity (bit per unit time)'); ax[1].invert_xaxis()
fig.tight_layout(); fs.save(fig, 'ch23_wk_ampchan', params=dict(q=q, meas_noise=mn, n=n))
print('info rates (bit per unit time, band 0.05-0.30 Hz)', {k: tuple(round(float(x), 3) for x in v) for k, v in rates.items()})
print('capacity vs |sigma|', dict(zip(np.abs(sgs), np.round(Cap, 3))), 'gain', gpk)
# item 27 numbers
C = lambda snr: 0.5*np.log2(1 + snr)
print('h=0.1,1,10 SNR', [(h, h*h) for h in (0.1, 1, 10)], 'C', [round(C(h*h), 4) for h in (0.1, 1, 10)])
g = 10.; sa = 1.0; print('amp after noise: SNR', g*g/(g*g + sa), 'C', C(g*g/(g*g + sa)), 'vs', C(1.0))
G = np.exp(5.0); P = 1e-6; sm = 0.01; print('flow gain e^5', G, 'SNR no gain', P/sm**2, 'C', C(P/sm**2), 'with gain', G*G*P/sm**2, 'C', C(G*G*P/sm**2))
