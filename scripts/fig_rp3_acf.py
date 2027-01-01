"""Autocorrelation and cross-correlation of simulated AR(1) 'probe' signals, showing R(0)>=|R(tau)| and the cross bounds."""
import numpy as np, matplotlib.pyplot as plt, figstyle as fs
rng = np.random.default_rng(5); n = 400000; a = 0.9; d = 15
w = rng.standard_normal(n); x = np.zeros(n)
for i in range(1, n): x[i] = a*x[i-1] + w[i]
x /= x.std()
y = np.roll(x, d) + 0.7*rng.standard_normal(n)   # y(t)=x(t-d)+noise
def R(u, v, k):  # E[u(t) v(t+k)]
    return np.mean(u[max(0, -k):n-max(0, k)]*v[max(0, k):n-max(0, -k)]) if True else 0
lags = np.arange(-60, 61)
Rx = np.array([R(x, x, k) for k in lags]); Rxy = np.array([R(x, y, k) for k in lags])
Ry0 = np.mean(y*y); Rx0 = np.mean(x*x)
print('Rx(0)',Rx0,'max|Rx|',np.abs(Rx).max(),'Ry(0)',Ry0,'max|Rxy|',np.abs(Rxy).max(),'bounds',np.sqrt(Rx0*Ry0),.5*(Rx0+Ry0),'peak lag',lags[np.argmax(Rxy)])
print('even err',np.abs(Rx-Rx[::-1]).max())
fig, ax = plt.subplots()
ax.plot(lags, Rx, 'k-', label='$R_X(\\tau)$'); ax.plot(lags, Rxy, 'r--', label='$R_{XY}(\\tau)$')
ax.axhline(Rx0, color='b', ls='-.', lw=1, label='$R_X(0)$'); ax.axhline(np.sqrt(Rx0*Ry0), color='c', ls=':', lw=1.4, label='$\\sqrt{R_X(0)R_Y(0)}$')
ax.axhline(.5*(Rx0+Ry0), color='m', ls=(0, (5, 1, 1, 1, 1, 1)), lw=1, label='$\\frac{1}{2}[R_X(0)+R_Y(0)]$')
ax.set_xlabel('lag $\\tau$ (samples)'); ax.set_ylabel('correlation'); ax.legend(loc='upper left', ncol=1, bbox_to_anchor=(1.0, 1.0)); ax.set_xlim(-60, 60); ax.set_ylim(-0.05, 1.4)
fs.save(fig, 'ch20_rp_acf', source_data=['simulated AR(1) a=0.9, seed 5'], params=dict(n=n, a=a, delay=d))
