"""wk3 item 32: observed frequency of a forced self-excited oscillator: additive (symmetry-breaking) and symmetric (z -> -z invariant) forcing."""
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
sg, w0, dt, T = 0.2, 1.0, 0.02, 700.
def obs_freq(rhs, Om):
    z = np.full(Om.shape, 0.3, complex); n = int(T/dt); t = 0.0; last = np.angle(z); acc = np.zeros(Om.shape); t0 = None
    for i in range(n):
        k1 = rhs(z, t, Om); k2 = rhs(z + .5*dt*k1, t + .5*dt, Om); k3 = rhs(z + .5*dt*k2, t + .5*dt, Om); k4 = rhs(z + dt*k3, t + dt, Om)
        z = z + dt/6*(k1 + 2*k2 + 2*k3 + k4); t += dt
        if i == n//2: last = np.angle(z); t0 = t
        if i > n//2: cur = np.angle(z); acc += np.angle(np.exp(1j*(cur - last))); last = cur
    return acc/(t - t0)
Om = np.linspace(0.3, 2.6, 231)
Fa, Fp = 0.05, 0.25
add = lambda z, t, O: (sg + 1j*w0)*z - np.abs(z)**2*z + Fa*np.exp(1j*O*t)
sym = lambda z, t, O: (sg + 1j*w0)*z - np.abs(z)**2*z + Fp*np.cos(O*t)*np.conj(z)
fa = obs_freq(add, Om); fsy = obs_freq(sym, Om)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
for a, f, ref, lab, c in [(ax[0], fa, 1, r'additive forcing, $F=%g$' % Fa, 'k'), (ax[1], fsy, 0.5, r'symmetric forcing, $F=%g$' % Fp, 'r')]:
    a.plot(Om, f, c + '.', ms=4, label=lab); a.plot(Om, ref*Om, 'b--', lw=1, label=r'$\omega_{obs}=%s\,\Omega$' % ('' if ref == 1 else r'\frac{1}{2}')); a.axhline(w0, color='c', ls=':', label=r'natural $\omega_0$')
    a.set_xlabel(r'$\Omega/\omega_0$'); a.set_ylabel(r'$\omega_{obs}/\omega_0$'); a.legend(fontsize=8, loc='upper left'); a.set_ylim(0.2, 2.0)
fig.tight_layout(); fs.save(fig, 'ch27_wk_lockfreq', params=dict(sigma=sg, Fa=Fa, Fp=Fp))
def band(f, ref):
    m = np.abs(f - ref*Om) < 2e-3; idx = np.where(m)[0]; return (Om[idx].min(), Om[idx].max()) if len(idx) else None
for nm, f, ref in [('add', fa, 1.0), ('sym', fsy, 0.5)]:
    m = np.abs(f - ref*Om) < 2e-3; idx = np.where(m)[0]; print(nm, 'locked Om range', Om[idx].min() if len(idx) else None, Om[idx].max() if len(idx) else None, 'n', len(idx))
print('sym: obs freq at Om=1.0, 2.0:', fsy[np.argmin(abs(Om-1))], fsy[np.argmin(abs(Om-2))], 'add at 2.0', fa[np.argmin(abs(Om-2))], 'add at 0.5', fa[np.argmin(abs(Om-0.5))])
