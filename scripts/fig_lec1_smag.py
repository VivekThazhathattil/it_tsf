"""LEC-p21: Smagorinsky LES of forced 1-D Burgers: the total dissipation is fixed by the injection, C_s only changes the resolved strain."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
NPZ = os.path.join(fs.ROOT, 'notes', 'onenote', 'lec1_smag.npz')
def run(Cs, N=128, Dl=2 * np.pi / 32, nu=1e-3, eps0=1.0, T=80):
    k = np.fft.fftfreq(N, 1 / N); kd = np.abs(k) < N / 3; x = 2 * np.pi * np.arange(N) / N
    u = 0.5 * np.sin(x) + 0.3 * np.sin(2 * x + 1); band = (np.abs(k) <= 2) & (np.abs(k) >= 1)
    def rhs(u):
        uh = np.fft.fft(u) * kd; ux = np.real(np.fft.ifft(1j * k * uh)); nus = nu + (Cs * Dl) ** 2 * np.abs(ux)
        ub = np.real(np.fft.ifft(uh * band)); f = eps0 * ub / np.mean(ub ** 2)      # constant-power forcing <u f> = eps0
        r = -1j * k * np.fft.fft(0.5 * u * u) * kd + 1j * k * np.fft.fft(nus * ux) * kd + np.fft.fft(f) * kd
        return np.real(np.fft.ifft(r)), ux, nus
    t = 0; s = []
    while t < T:
        _, ux, nus = rhs(u); dt = min(0.4 * (2 * np.pi / N) / max(np.abs(u).max(), 1e-3), 0.2 * (2 * np.pi / N) ** 2 / nus.max())
        k1 = rhs(u)[0]; k2 = rhs(u + dt / 2 * k1)[0]; k3 = rhs(u + dt / 2 * k2)[0]; k4 = rhs(u + dt * k3)[0]; u = u + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4); t += dt
        if t > T / 2: _, ux, nus = rhs(u); s.append((np.mean(nu * ux ** 2), np.mean((nus - nu) * ux ** 2), np.sqrt(np.mean(ux ** 2)), 0.5 * np.mean(u ** 2)))
    return np.mean(s, 0)
Cs = np.array([0.05, 0.1, 0.17, 0.3, 0.5])
if os.path.exists(NPZ): res = np.load(NPZ)['res']
else:
    res = np.array([run(c) for c in Cs]); np.savez(NPZ, Cs=Cs, res=res)
print('C_s, eps_mol, eps_sgs, total, rms(u_x), mean energy')
for c, r in zip(Cs, res): print('%.2f  %.4f  %.4f  %.4f  %.3f  %.3f' % (c, r[0], r[1], r[0] + r[1], r[2], r[3]))
sl = np.polyfit(np.log(Cs), np.log(res[:, 2]), 1)[0]; print('fitted exponent of rms(u_x) vs C_s: %.3f (expect about -2/3)' % sl)
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.2))
ax[0].plot(Cs, res[:, 0], 'bs--', ms=4, label=r'molecular $\nu\langle u_x^2\rangle$'); ax[0].plot(Cs, res[:, 1], 'r^-.', ms=4, label=r'model $\langle\nu_s u_x^2\rangle$'); ax[0].plot(Cs, res[:, 0] + res[:, 1], 'ko-', ms=4, label='total')
ax[0].set_ylim(0, 1.15); ax[0].set_xlabel(r'Smagorinsky constant $C_s$'); ax[0].set_ylabel(r'dissipation (injection $=1$)'); ax[0].legend(loc='center right', fontsize=8)
ax[1].loglog(Cs, res[:, 2], 'ko', ms=5, label='simulation'); ax[1].loglog(Cs, res[1, 2] * (Cs / Cs[1]) ** (-2 / 3), 'r--', label=r'$C_s^{-2/3}$')
ax[1].set_xlabel(r'Smagorinsky constant $C_s$'); ax[1].set_ylabel(r'rms resolved strain $\langle u_x^2\rangle^{1/2}$'); ax[1].legend(loc='upper right')
for a, tt in zip(ax, 'ab'): a.text(0.02, 0.92, '(%s)' % tt, transform=a.transAxes)
fig.tight_layout(); fs.save(fig, 'ch14_lec_smag', source_data=[NPZ], params=dict(N=128, Delta=2 * np.pi / 32, nu=1e-3, eps0=1.0, T=80))
