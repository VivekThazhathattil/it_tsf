"""c2a: spectral energy balance of decaying Burgers turbulence: E(k), D(k), T(k), flux Pi(k) (ch29_c2_burgersT)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
N = 1024; L = 2*np.pi; x = L*np.arange(N)/N; k = np.fft.fftfreq(N, 1/N); nu = 0.01
kc = N//3; mask = (abs(k) <= kc)
rng = np.random.default_rng(3)
uh = np.zeros(N, complex)
for m in range(1, 41):
    uh[m] = rng.standard_normal()+1j*rng.standard_normal(); uh[m] *= m**-1.0*np.exp(-(m/20.)**2)
uh[-40:] = np.conj(uh[1:41][::-1]); u = np.fft.ifft(uh).real*N; u /= np.sqrt(np.mean(u**2))*1.0   # rms 1
uh = np.fft.fft(u)/N*mask
def rhs(uh):
    u = np.fft.ifft(uh*N).real; G = np.fft.fft(0.5*u*u)/N*1j*k*mask   # FT of u u_x = d(u^2/2)/dx
    return -G-nu*k**2*uh, G
t, dt, T = 0.0, 5e-4, 1.5
while t < T-1e-12:
    k1, _ = rhs(uh); k2, _ = rhs(uh+0.5*dt*k1); k3, _ = rhs(uh+0.5*dt*k2); k4, _ = rhs(uh+dt*k3); uh = uh+dt/6*(k1+2*k2+2*k3+k4); t += dt
_, G = rhs(uh)
e = 0.5*abs(uh)**2; Tm = -np.real(np.conj(uh)*G); Dm = 2*nu*k**2*e   # per mode, gain T
sel = np.arange(1, N//2)
E = 2*e[sel]; Tk = 2*Tm[sel]; D = 2*Dm[sel]   # fold +k and -k : E(k) with sum_k E = K
dTdt = Tk-D
Pi = -np.cumsum(Tk)
print('sum T over all modes', Tm.sum(), ' sum |T|', abs(Tm).sum(), ' K', e.sum(), ' eps', Dm.sum(), ' mean u^2/2', 0.5*np.mean(np.fft.ifft(uh*N).real**2))
print('max Pi', Pi.max(), 'at k', sel[Pi.argmax()], ' k of sign change of T', sel[np.where(np.diff(np.sign(Tk)) != 0)[0][:4]])
print('T<0 for k<=', sel[np.where(Tk < 0)[0].max()] if (Tk < 0).any() else None, ' count T<0', (Tk < 0).sum(), ' energy peak at k=', sel[E.argmax()])
print('check dE/dt via formula equals finite difference: skipped; budget dK/dt=-eps:', -Dm.sum())
eps = Dm.sum()
fig, axs = plt.subplots(1, 3, figsize=(7.8, 2.8))
kk = sel
axs[0].loglog(kk, E, 'k-', label='$E(k)$'); axs[0].loglog(kk, D, 'r--', label='$D(k)=2\\nu k^2E$')
axs[0].loglog(kk, E[0]*kk**-2.0, 'b:', lw=0.8, label='$k^{-2}$'); axs[0].set_xlim(1, 600); axs[0].set_ylim(1e-8, 1)
axs[0].set_xlabel('wavenumber $k$'); axs[0].set_ylabel('spectra'); axs[0].legend(loc='lower left', fontsize=7)
kp = kk <= 340
axs[1].semilogx(kk[kp], Tk[kp]/eps, 'k-', label='$T(k)/\\varepsilon$'); axs[1].semilogx(kk[kp], -D[kp]/eps, 'r--', label='$-D(k)/\\varepsilon$')
axs[1].set_yscale('symlog', linthresh=1e-3); axs[1].axhline(0, color='k', lw=0.4); axs[1].set_xlabel('wavenumber $k$'); axs[1].set_ylabel('rate / $\\varepsilon$'); axs[1].legend(loc='lower right', fontsize=7)
axs[2].semilogx(kk[kp], Pi[kp]/eps, 'b-.'); axs[2].axhline(1, color='k', lw=0.4, ls=':'); axs[2].set_xlabel('wavenumber $k$'); axs[2].set_ylabel('$\\Pi(k)/\\varepsilon$')
fig.subplots_adjust(wspace=0.7)
fs.save(fig, 'ch29_c2_burgersT', source_data=['computed by this script (pseudo-spectral Burgers, N=1024, 2/3 rule, RK4)'], params=dict(N=N, nu=nu, t=T, dt=dt, seed=3))
print('Pi/eps max', Pi.max()/eps, 'T/eps at k=1,2,3,5,6,10,50', [round(Tk[i-1]/eps, 4) for i in (1, 2, 3, 5, 6, 10, 50)], 'D/eps at 1, 50', D[0]/eps, D[49]/eps, 'Pi/eps at 1,5,20,100', [round(Pi[i-1]/eps, 3) for i in (1, 5, 20, 100)])
