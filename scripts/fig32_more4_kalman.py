"""Scalar Kalman filter for an Ornstein-Uhlenbeck (AR(1)) velocity signal observed with noise; steady-state Riccati solution vs simulation."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, matplotlib.pyplot as plt
sig2, T, dt = 1.0, 1.0, 0.2   # signal variance (m/s)^2, integral time (s), sampling interval (s)
a = np.exp(-dt/T); q = sig2*(1-a**2)
def steady(r):
    # prior covariance P = a^2 P r/(P+r) + q  ->  P^2 + (r(1-a^2) - q) P - q r = 0
    b = r*(1-a**2)-q; P = (-b+np.sqrt(b*b+4*q*r))/2; K = P/(P+r); return P, (1-K)*P, K
print('a=%.4f q=%.4f' % (a, q))
rng = np.random.default_rng(6); n = 20000; res = {}
for r in [0.01, 0.1, 0.5, 2.0]:
    x = np.zeros(n); y = np.zeros(n); xe = np.zeros(n); x[0] = rng.standard_normal()
    for i in range(1, n): x[i] = a*x[i-1]+np.sqrt(q)*rng.standard_normal()
    y = x+np.sqrt(r)*rng.standard_normal(n); P, Pp, K = steady(r); xp = 0.; est = np.zeros(n)
    for i in range(n):
        pred = a*xp if i else 0.; xp = pred+K*(y[i]-pred); est[i] = xp
    res[r] = (P, Pp, K, np.mean((y-x)**2), np.mean((est-x)**2), np.mean((np.r_[0, a*est[:-1]]-x)**2)); 
    print('r=%.2f: K=%.3f prior P=%.4f post=%.4f | sim MSE raw=%.4f filtered=%.4f | bits/sample=%.3f' % (r, K, P, Pp, res[r][3], res[r][4], 0.5*np.log2(P/Pp)))
r = 0.5; x = np.zeros(400); x[0] = 0.5
for i in range(1, 400): x[i] = a*x[i-1]+np.sqrt(q)*rng.standard_normal()
y = x+np.sqrt(r)*rng.standard_normal(400); P, Pp, K = steady(r); est = np.zeros(400); xp = 0.
for i in range(400): pred = a*xp; xp = pred+K*(y[i]-pred); est[i] = xp
fig, ax = plt.subplots(1, 2, figsize=(8.6, 3.3)); s = slice(0, 100); tt = np.arange(400)*dt
ax[0].plot(tt[s], y[s], 'c.', ms=4, label='noisy measurement'); ax[0].plot(tt[s], x[s], 'k', label='true $u^\\prime$'); ax[0].plot(tt[s], est[s], 'r--', label='Kalman estimate')
ax[0].set_xlabel(r'$t$ (s)'); ax[0].set_ylabel(r'$u^\prime$ (m/s)'); ax[0].set_ylim(-2.6, 3.6); ax[0].legend(loc='upper center', ncol=3, fontsize=7, columnspacing=0.8, handlelength=1.5)
rr = np.logspace(-3, 1, 100); ps = np.array([steady(v)[1] for v in rr]); ax[1].loglog(rr, rr, 'k', label='raw measurement'); ax[1].loglog(rr, ps, 'r--', label='Kalman posterior'); ax[1].loglog(rr, np.full_like(rr, sig2), 'b:', label='no measurement')
ax[1].set_xlabel(r'sensor noise variance $r$ (m$^2$/s$^2$)'); ax[1].set_ylabel(r'error variance (m$^2$/s$^2$)'); ax[1].legend(loc='upper left', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch32_more4_kalman', source_data=['synthetic AR(1), seed 6'], params=dict(sig2=sig2, T=T, dt=dt))
