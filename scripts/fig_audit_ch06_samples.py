import numpy as np, figstyle as fs
plt = fs.plt; LS = fs.LS
rng = np.random.default_rng(3)
W = 1.0; m = np.arange(-4, 5); x = np.array([0.8, -0.5, 1.3, 0.6, -1.0, -0.3, 0.9, 1.2, -0.6]); sig = 0.25
z = rng.normal(0, sig, m.size); t = np.linspace(-4.5, 4.5, 1200)
wave = lambda c: sum(ci*np.sinc(W*t - mi) for ci, mi in zip(c, m))
fig, ax = plt.subplots(1, 2, figsize=(7.6, 2.9))
ax[0].plot(t, wave(x), 'k-', label='bandlimited waveform $x(t)$')
ax[0].plot(m/W, x, 'ro', label='samples $X_i=x(i/W)$')
for mi, xi in zip(m, x): ax[0].plot(t, xi*np.sinc(W*t - mi), 'b:', lw=0.7)
ax[0].plot([], [], 'b:', label='one sinc pulse per sample')
ax[0].set_xlabel('time $t$ (units of $1/W$)'); ax[0].set_ylabel('amplitude (V)'); ax[0].legend(loc='lower left', fontsize=7)
ax[1].plot(t, wave(x), 'k-', lw=0.8, label='transmitted $x(t)$')
ax[1].plot(t, wave(x+z), 'r--', label='received $y(t)=x(t)+z(t)$')
ax[1].plot(m/W, x+z, 'rs', ms=4, label='$Y_i=X_i+Z_i$')
ax[1].set_xlabel('time $t$ (units of $1/W$)'); ax[1].set_ylabel('amplitude (V)'); ax[1].legend(loc='lower left', fontsize=7)
for a in ax: a.set_ylim(-2.3, 2.1)
fig.tight_layout(); fs.save(fig, 'ch06_audit_samples', params=dict(W=W, noise_sd=sig, seed=3))
