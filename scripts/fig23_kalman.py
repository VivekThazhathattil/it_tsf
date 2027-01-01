"""Scalar Kalman filter as precision-weighted information fusion; entropy reduction."""
from fig23_common import *
rng = np.random.default_rng(3); T = 200; a = 0.98; q = 0.05**2; R = 0.5**2
x = np.zeros(T); z = np.zeros(T)
for t in range(1, T): x[t] = a*x[t-1]+np.sqrt(q)*rng.normal()
z = x+np.sqrt(R)*rng.normal(size=T)
m = np.zeros(T); P = np.zeros(T); Pp = np.zeros(T); m[0] = 0; P[0] = 1.0
for t in range(1, T):
    mp = a*m[t-1]; Pp[t] = a*a*P[t-1]+q; K = Pp[t]/(Pp[t]+R); m[t] = mp+K*(z[t]-mp); P[t] = (1-K)*Pp[t]
print('steady P', P[-1], 'K', K, 'precision check', 1/P[-1], 1/Pp[-1]+1/R, 'info gain bits/step', 0.5*np.log2(Pp[-1]/P[-1]))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
ax[0].plot(z, 'c.', ms=3, label='measurement'); ax[0].plot(x, 'k-', label='truth'); ax[0].plot(m, 'r--', label='Kalman estimate'); ax[0].fill_between(np.arange(T), m-2*np.sqrt(P), m+2*np.sqrt(P), color='r', alpha=0.15)
ax[0].set_xlabel('step $n$'); ax[0].set_ylabel('state'); ax[0].legend(fontsize=7, ncol=3, loc='upper center'); ax[0].set_ylim(-2.5, 2.5)
ax[1].plot(np.arange(1, T), 0.5*np.log2(Pp[1:]/P[1:]), 'k-'); ax[1].set_xlabel('step $n$'); ax[1].set_ylabel(r'gain (bit/step)')
print('rms err kalman', np.sqrt(np.mean((m[50:]-x[50:])**2)), 'raw meas', np.sqrt(np.mean((z[50:]-x[50:])**2)))
fs.save(fig, 'ch23_kalman', params=dict(a=a, q=q, R=R))
