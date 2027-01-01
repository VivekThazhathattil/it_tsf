"""Lorenz x(t): average mutual information vs delay, autocorrelation, and delay reconstructions."""
from fig23_common import *
sg, rho, bt = 10.0, 28.0, 8/3
def f(s): return np.stack([sg*(s[:, 1]-s[:, 0]), s[:, 0]*(rho-s[:, 2])-s[:, 1], s[:, 0]*s[:, 1]-bt*s[:, 2]], 1)
def rk4(s, dt): k1 = f(s); k2 = f(s+dt/2*k1); k3 = f(s+dt/2*k2); k4 = f(s+dt*k3); return s+dt/6*(k1+2*k2+2*k3+k4)
dt = 0.01; s = np.array([[1., 1, 1]])
for i in range(3000): s = rk4(s, dt)
X = np.empty((400000, 3))
for i in range(len(X)): s = rk4(s, dt); X[i] = s[0]
x = X[:, 0]
def mi(a, b, B=40):
    h, _, _ = np.histogram2d(a, b, B); p = h/h.sum(); pa = p.sum(1, keepdims=True); pb = p.sum(0, keepdims=True); m = p > 0
    return (p[m]*np.log2(p[m]/(pa@pb)[m])).sum()
lags = np.arange(0, 400, 4); ami = np.array([mi(x[:len(x)-l], x[l:]) for l in lags]); xm = x-x.mean()
ac = np.array([np.mean(xm[:len(x)-l]*xm[l:])/xm.var() for l in lags])
imin = np.where((ami[1:-1] < ami[:-2]) & (ami[1:-1] < ami[2:]))[0][0]+1; izero = np.where(ac < 0)[0][0]
print('first AMI min at', lags[imin]*dt, 'first ac zero', lags[izero]*dt, 'ac 1/e', lags[np.where(ac < 1/np.e)[0][0]]*dt, 'AMI(0)', ami[0], ami[imin])
fig, ax = plt.subplots(1, 3, figsize=(7.8, 2.7))
ax[0].plot(lags*dt, ami/ami[0], 'k-', label='average mutual information'); ax[0].plot(lags*dt, ac, 'r--', label='autocorrelation'); ax[0].axhline(0, color='0.5', lw=0.5)
ax[0].axvline(lags[imin]*dt, color='b', ls=':'); ax[0].set_xlabel(r'delay $\tau$'); ax[0].set_ylabel('normalised'); ax[0].legend(fontsize=7)
for a, tau, t in [(ax[1], 0.03, 'small'), (ax[2], lags[imin]*dt, 'MI-min')]:
    k = int(round(tau/dt)); a.plot(x[:40000-k][::1], x[k:40000], 'k-', lw=0.2); a.set_xlabel('$x(t)$'); a.set_ylabel(r'$x(t+\tau)$')
    print(t, tau)
fs.save(fig, 'ch23_embedding', params=dict(dt=dt, taus=[0.03, float(lags[imin]*dt)]))
