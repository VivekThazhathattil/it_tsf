"""Kuramoto-Sivashinsky u_t + u u_x + u_xx + u_xxxx = 0, L=22, ETDRK4 (Kassam-Trefethen): sensitivity to 1e-14 perturbation, Lyapunov exponent, statistics."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, matplotlib.pyplot as plt
L, N, dt = 22., 64, 0.25
x = L*np.arange(N)/N; k = 2*np.pi/L*np.fft.fftfreq(N, 1./N); k[N//2] = 0
kl = 2*np.pi/L*np.fft.fftfreq(N, 1./N); Lop = kl**2 - kl**4; E = np.exp(dt*Lop); E2 = np.exp(dt*Lop/2); M = 32
r = np.exp(1j*np.pi*(np.arange(1, M+1)-.5)/M); LR = dt*Lop[:, None] + r[None, :]
Q = dt*np.real(np.mean((np.exp(LR/2)-1)/LR, 1)); f1 = dt*np.real(np.mean((-4-LR+np.exp(LR)*(4-3*LR+LR**2))/LR**3, 1))
f2 = dt*np.real(np.mean((2+LR+np.exp(LR)*(-2+LR))/LR**3, 1)); f3 = dt*np.real(np.mean((-4-3*LR-LR**2+np.exp(LR)*(4-LR))/LR**3, 1))
g = -0.5j*k
def step(v):
    Nv = g*np.fft.fft(np.real(np.fft.ifft(v))**2); a = E2*v+Q*Nv; Na = g*np.fft.fft(np.real(np.fft.ifft(a))**2)
    b = E2*v+Q*Na; Nb = g*np.fft.fft(np.real(np.fft.ifft(b))**2); c = E2*a+Q*(2*Nb-Nv); Nc = g*np.fft.fft(np.real(np.fft.ifft(c))**2)
    v = E*v+Nv*f1+2*(Na+Nb)*f2+Nc*f3
    return np.fft.fft(np.real(np.fft.ifft(v)))   # project onto real fields (else the discarded imaginary part grows linearly)
u0 = np.cos(2*np.pi*x/L)*(1+np.sin(2*np.pi*x/L)); v = np.fft.fft(u0)
for _ in range(int(200/dt)): v = step(v)      # spin-up onto the attractor
v1 = v.copy(); rng = np.random.default_rng(5); pert = 1e-14*rng.standard_normal(N); v2 = np.fft.fft(np.real(np.fft.ifft(v))+pert)
T = 1500.; ns = int(T/dt); t = np.arange(ns+1)*dt; d = np.zeros(ns+1); e1 = np.zeros(ns+1); e2 = np.zeros(ns+1); sn = np.zeros((ns+1, 2))
for n in range(ns+1):
    a, b = np.real(np.fft.ifft(v1)), np.real(np.fft.ifft(v2)); d[n] = np.sqrt(np.mean((a-b)**2)); e1[n] = np.mean(a**2); e2[n] = np.mean(b**2); sn[n] = a[0], b[0]
    v1, v2 = step(v1), step(v2)
m = (t > 20) & (d < 1e-3); lam = np.polyfit(t[m], np.log(d[m]), 1)[0]
tsat = t[np.argmax(d > 0.5*np.sqrt(np.mean(e1)))]
print('Lyapunov exponent (growth of separation) = %.4f ; d0=%.2e ; saturation at t=%.1f ; predicted ln(1/d0)/lam=%.1f' % (lam, d[0], tsat, np.log(np.sqrt(np.mean(e1))/d[0])/lam))
print('mean energy: run1 %.3f run2 %.3f   (t>200); rms energy fluct %.3f %.3f' % (e1[t > 200].mean(), e2[t > 200].mean(), e1[t > 200].std(), e2[t > 200].std()))
print('bits/time = lam/ln2 = %.4f ; initial 1e-14 relative to rms -> %.1f bits' % (lam/np.log(2), np.log2(np.sqrt(np.mean(e1))/d[0])))
fig, ax = plt.subplots(1, 3, figsize=(10.5, 3.3))
ax[0].semilogy(t[:int(900/dt)], d[:int(900/dt)], 'k'); tt = t[t < 600]; ax[0].semilogy(tt, d[0]*np.exp(lam*tt), 'r--', label=r'$d_0\mathrm{e}^{\lambda t}$, $\lambda=%.3f$' % lam)
ax[0].set_xlabel(r'$t$'); ax[0].set_ylabel(r'rms separation $d(t)$'); ax[0].legend(loc='lower right', fontsize=8)
w = (t > 520) & (t < 720); ax[1].plot(t[w], sn[w, 0], 'k', label='run 1'); ax[1].plot(t[w], sn[w, 1], 'r--', label='run 2 ($10^{-14}$ perturbation)'); ax[1].set_xlabel(r'$t$'); ax[1].set_ylabel(r'$u(x=0,t)$'); ax[1].set_ylim(-2.6, 4.2); ax[1].legend(loc='upper left', fontsize=7)
bins = np.linspace(0, 2.5, 40); ax[2].hist(e1[t > 700], bins, histtype='step', density=True, color='k', label='run 1'); ax[2].hist(e2[t > 700], bins, histtype='step', density=True, color='r', ls='--', label='run 2')
ax[2].set_xlim(0.5, 2.6); ax[2].set_xlabel(r'$\langle u^2\rangle_x$'); ax[2].set_ylabel('PDF'); ax[2].legend(loc='upper right')
fig.tight_layout(); fs.save(fig, 'ch32_more4_chaos', source_data=['KS ETDRK4 simulation, seed 5'], params=dict(L=L, N=N, dt=dt, pert=1e-14, T=T))
