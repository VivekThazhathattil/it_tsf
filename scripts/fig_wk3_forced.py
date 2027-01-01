"""wk3 items 26 and 32: forced Stuart-Landau oscillator (stable vs unstable global mode; additive vs symmetric forcing)."""
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
w0 = 1.0
def rk4(f, z, t, dt):
    k1 = f(z, t); k2 = f(z + .5*dt*k1, t + .5*dt); k3 = f(z + .5*dt*k2, t + .5*dt); k4 = f(z + dt*k3, t + dt)
    return z + dt/6*(k1 + 2*k2 + 2*k3 + k4)
def run(rhs, Om, T, dt=0.02, z0=0.1):
    z = np.full(Om.shape, z0, complex); n = int(T/dt); ph = None; res = {}
    nb = int(0.5*n)
    zs = np.zeros(Om.shape, complex); amp = np.zeros(Om.shape, complex); th0 = None; t = 0.0
    for i in range(n):
        z = rk4(lambda zz, tt: rhs(zz, tt, Om), z, t, dt); t += dt
        if i == nb: th0 = np.unwrap(np.angle(z)) if False else np.angle(z).copy(); acc = np.zeros(Om.shape); last = np.angle(z).copy(); t0 = t
        if i > nb:
            cur = np.angle(z); acc += (np.angle(np.exp(1j*(cur - last)))); last = cur
            amp += z*np.exp(-1j*Om*t)*dt
    return acc/(t - t0), amp/(t - t0), z
# item 26: additive forcing F e^{i Om t}; sigma<0 (stable global mode) and sigma>0
Om = np.linspace(0.5, 1.5, 81); F = 0.02
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
res26 = {}
for sg, ls, c in [(-0.5, '-', 'k'), (-0.1, '--', 'r'), (-0.02, '-.', 'b')]:
    G = 1/np.sqrt((Om - w0)**2 + sg**2)
    ax[0].semilogy(Om, G, color=c, ls=ls, label=r'$\sigma=%g$' % sg)
rhs = lambda z, t, O: (-0.1 + 1j*w0)*z - np.abs(z)**2*z + F*np.exp(1j*O*t)
Os = np.linspace(0.6, 1.4, 17); om_obs, amp, z = run(rhs, Os, 800.)
ax[0].semilogy(Os, np.abs(amp)/F, 'ro', mfc='none', label=r'simulation, $\sigma=-0.1$')
res26['stable_peak_theory'] = 1/0.1; res26['stable_peak_sim'] = np.abs(amp)[8]/F
rhs = lambda z, t, O: (0.2 + 1j*w0)*z - np.abs(z)**2*z + F*np.exp(1j*O*t)
Osu = np.linspace(0.5, 1.5, 41); om_u, ampu, zu = run(rhs, Osu, 800.)
ax[0].semilogy(Osu, np.abs(ampu)/F, 'c^', ms=4, label=r'simulation, $\sigma=+0.2$')
ax[0].set_xlabel(r'$\Omega/\omega_0$'); ax[0].set_ylabel(r'$|\hat z(\Omega)|/F$'); ax[0].legend(loc='upper right', fontsize=8)
ax[0].set_ylim(0.8, 3e2)
# (b) amplitude of response vs forcing amplitude at resonance, stable vs unstable
Fs = np.logspace(-3, -0.5, 14); sd = {}
for sg, c, mk in [(-0.1, 'r', 'o'), (0.2, 'c', '^')]:
    out = []
    for Fi in Fs:
        rh = lambda z, t, O, Fi=Fi, sg=sg: (sg + 1j*w0)*z - np.abs(z)**2*z + Fi*np.exp(1j*O*t)
        _, a, _ = run(rh, np.array([1.0]), 600.); out.append(abs(a[0]))
    sd[sg] = np.array(out); ax[1].loglog(Fs, out, mk + '-', color=c, ms=4, label=r'$\sigma=%g$' % sg)
ax[1].loglog(Fs, Fs/0.1, 'k:', label=r'linear $F/|\sigma|$'); ax[1].axhline(np.sqrt(0.2), color='b', ls='-.', lw=1)
ax[1].set_xlabel(r'$F$'); ax[1].set_ylabel(r'$|\hat z(\omega_0)|$'); ax[1].legend(fontsize=8, loc='lower right')
fig.tight_layout(); fs.save(fig, 'ch27_wk_forced', params=dict(F=F, w0=w0))
print('item26 peak theory', res26, 'unstable amp at Om=1', np.abs(ampu)[20], 'sqrt(0.2)', np.sqrt(0.2))
print('unstable amp |z(Om)| at Om=0.6,0.8,1.0,1.2,1.4', [round(abs(ampu[np.argmin(abs(Osu-o))]),4) for o in (0.6, 0.8, 1.0, 1.2, 1.4)])
print('unstable observed freq at Om=0.9,0.95,1.05', [round(om_u[np.argmin(abs(Osu-o))],4) for o in (0.9, 0.95, 1.05)])
print('stable amp |z|/F at Om 0.6,1.0,1.4 sim', [round(abs(amp[i])/F,3) for i in (0, 8, 16)], 'theory', [round(1/np.sqrt((o-1)**2+0.01),3) for o in (0.6,1,1.4)])
for k, v in sd.items(): print('sigma', k, 'resp amp vs F', np.round(v[[0, 4, 8, 13]], 4), 'F', np.round(Fs[[0, 4, 8, 13]], 4))
