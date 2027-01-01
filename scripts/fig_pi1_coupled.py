"""PI1#5: per-direction rate of a symmetric bidirectional Gaussian channel, decoupled vs coupled by residual self-interference."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
dB = np.linspace(0, 40, 401); s = 10**(dB / 10)   # s = h^2 P / sigma^2
Cdec = 0.5 * np.log2(1 + s)
kap = [0.1, 0.01, 0.001]
Ccpl = {k: 0.5 * np.log2(1 + s / (1 + k * s)) for k in kap}   # self-interference power k*P, treated as noise
Chd = 0.5 * Cdec
fig, ax = plt.subplots(figsize=(5.2, 3.4))
ax.plot(dB, Cdec, 'k-', label=r'decoupled ($\kappa=0$)')
for k, st, c in zip(kap, ['--', '-.', ':'], 'rbc'): ax.plot(dB, Ccpl[k], c + st, label=r'coupled, $\kappa=%g$ ($%d$ dB)' % (k, round(10*np.log10(k))))
ax.plot(dB, Chd, 'm', ls=(0, (5, 1, 1, 1, 1, 1)), label='half duplex (time sharing)')
ax.set_xlabel(r'SNR of one direction, $h^2P/\sigma^2$ (dB)'); ax.set_ylabel('rate per direction (bit/use)'); ax.legend(loc='upper left', fontsize=8)
fs.save(fig, 'ch23_pi_coupled', params=dict(kappas=kap))
for d in (10, 20, 30, 40):
    i = int(d * 10); print(d, 'dec %.3f' % Cdec[i], ' '.join('k=%g:%.3f' % (k, Ccpl[k][i]) for k in kap), 'HD %.3f' % Chd[i])
print('limits', [0.5 * np.log2(1 + 1 / k) for k in kap])
# crossover coupled(k) = half duplex
for k in kap:
    d = dB[np.argmax(Ccpl[k] < Chd)] if np.any(Ccpl[k] < Chd) else None; print('k', k, 'FD below HD from dB', d)
# worked example numbers
print('ex: h=(.8,.5) P=10 sig=1', 0.5*np.log2(1+.64*10), 0.5*np.log2(1+.25*10))
print('ex coupled kappa=.01 s=100:', 0.5*np.log2(1+100/(1+1)), 'dec', 0.5*np.log2(101))
