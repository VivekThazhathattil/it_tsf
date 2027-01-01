"""ch15 more4: Galerkin-truncated inviscid Burgers equation: energy is conserved, the spectrum relaxes toward equipartition (a flat spectrum up to the cutoff)."""
from figstyle import *
M, K = 256, 64; dt = 2e-3; x = 2*np.pi*np.arange(M)/M; k = np.fft.fftfreq(M, 1/M); mask = (np.abs(k) <= K)
def rhs(uh): u = np.fft.ifft(uh).real; return -0.5j*k*np.fft.fft(u*u)*mask
uh = np.fft.fft(np.sin(x))*mask; E0 = 0.5*np.sum(np.abs(uh)**2)/M**2
def spec(uh): return (np.abs(uh)**2/M**2)[1:K+1]   # one-sided shell energy = |uh_k|^2 (k and -k each give 1/2|.|^2)
snaps = {}; targets = {0.5: None, 1.5: None, 4.0: None, 20.0: None}; avg = np.zeros(K); navg = 0; E_t = []
n = int(round(200/dt))
for i in range(1, n+1):
    a = rhs(uh); b = rhs(uh+dt/2*a); c = rhs(uh+dt/2*b); d = rhs(uh+dt*c); uh = uh+dt/6*(a+2*b+2*c+d); t = i*dt
    for tt in targets:
        if abs(t-tt) < dt/2: snaps[tt] = spec(uh)
    if t > 100: avg += spec(uh); navg += 1
    if i % 500 == 0: E_t.append((t, 0.5*np.sum(np.abs(uh)**2)/M**2))
avg /= navg; E_end = 0.5*np.sum(np.abs(uh)**2)/M**2
print('energy initial %.6f final %.6f (drift %.2e)' % (E0, E_end, abs(E_end-E0)/E0)); print('equipartition level E/K = %.5f ; time-averaged (t in 100..200) mean over k=1..K %.5f' % (E0/K, avg.mean()))
for q in (1, 5, 10, 20, 40, 60, 64): print('k=%d: avg %.5f ratio to equipartition %.3f' % (q, avg[q-1], avg[q-1]/(E0/K)))
print('fraction of energy in k>K/2 at t=100..200: %.3f (equipartition: 0.5)' % (avg[K//2:].sum()/avg.sum()))
for tt, s in snaps.items(): print('t=%.1f fraction in k>K/2: %.4f' % (tt, s[K//2:].sum()/s.sum()))
kk = np.arange(1, K+1); fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.3))
for (tt, s), c, ls in zip(snaps.items(), 'krbc', ('-', '--', '-.', ':')): ax[0].loglog(kk, s, color=c, ls=ls, label='$t=%g$ s' % tt)
ax[0].loglog(kk, avg, 'm-', lw=1.2, label=r'$t\in[100,200]$ s, averaged'); ax[0].axhline(E0/K, color='g', ls=(0, (5, 1, 1, 1)), label='equipartition $E_0/K$'); ax[0].set_ylim(1e-8, 1); ax[0].set_xlabel(r'$\kappa$ (rad/m)'); ax[0].set_ylabel(r'$|\hat u_\kappa|^2$ (m$^2$/s$^2$)'); ax[0].legend(loc='lower left', fontsize=8)
Et = np.array(E_t); ax[1].plot(Et[:, 0], (Et[:, 1]/E0-1)*1e5, 'k-'); ax[1].set_ylim(-10, 10); ax[1].set_xlabel('$t$ (s)'); ax[1].set_ylabel(r'$[E(t)/E(0)-1]\times10^{5}$')
fig.tight_layout(); save(fig, 'ch15_more4_thermal', params=dict(M=M, K=K, dt=dt))
