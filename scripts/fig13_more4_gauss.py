"""ch13 more4: random-phase Gaussian surrogate of a Burgers field has the same spectrum but no energy flux, S3=0, zero gradient skewness."""
from figstyle import *
N, nu, T, dt = 4096, 2e-3, 2.0, 5e-4
x = 2*np.pi*np.arange(N)/N; k = np.fft.fftfreq(N, 1/N); kd = np.abs(k) < N/3
rng = np.random.default_rng(3)
def deriv(uh): return 1j*k*uh
def nl(uh):
    u = np.fft.ifft(uh).real; return -0.5j*k*np.fft.fft(u*u)*kd
amp = np.where((np.abs(k) > 0) & (np.abs(k) <= 8), 1/np.maximum(np.abs(k), 1), 0)
u0h = amp*np.exp(2j*np.pi*rng.random(N)); u0h = (u0h+np.conj(u0h[(-np.arange(N)) % N]))/2
u0h *= 1.0/np.std(np.fft.ifft(u0h).real)*0.7
uh = u0h.copy(); E = np.exp(-nu*k**2*dt/2)
for n in range(int(T/dt)):
    k1 = nl(uh); a = E*(uh+dt/2*k1); k2 = nl(a); b = E*uh+dt/2*k2; k3 = nl(b)
    c = E**2*uh+dt*E*k3; k4 = nl(c); uh = E**2*uh+dt/6*(E**2*k1+2*E*(k2+k3)+k4)
u = np.fft.ifft(uh).real
def surrogate():
    ph = np.exp(2j*np.pi*rng.random(N)); neg = (-np.arange(N)) % N; ph = np.where(np.arange(N) <= N//2, ph, np.conj(ph[neg])); ph[0] = 1; ph[N//2] = 1
    return np.abs(uh)*ph
def stats(uh_):
    u_ = np.fft.ifft(uh_).real; ux = np.fft.ifft(1j*k*uh_).real; sk = np.mean(ux**3)/np.mean(ux**2)**1.5
    ru = np.unique(np.round(np.logspace(0, np.log10(N/4), 40)).astype(int)); S3 = []
    for m in ru: d = np.roll(u_, -m)-u_; S3.append(np.mean(d**3))
    Tk = np.real(np.conj(uh_)*nl(uh_))/N**2
    Pi = -np.cumsum((Tk+Tk[(-np.arange(N)) % N])[:N//3])[1:] + 0*Tk[0]
    return sk, ru*2*np.pi/N, np.array(S3), Pi
skU, rU, S3U, PiU = stats(uh)
R = [stats(surrogate()) for _ in range(200)]
skG = np.array([r[0] for r in R]); S3G = np.array([r[2] for r in R]); PiG = np.array([r[3] for r in R]); rG = R[0][1]
eps = nu*np.mean(np.fft.ifft(1j*k*uh).real**2)
print('skew u_x Burgers %.2f ; surrogates mean %.3f std %.3f' % (skU, skG.mean(), skG.std()))
print('S3 at r~0.05: Burgers %.3e ; surrogate mean %.2e std %.2e' % (np.interp(0.05, rU, S3U), np.interp(0.05, rG, S3G.mean(0)), np.interp(0.05, rG, S3G.std(0))))
print('S2(0.05)', np.mean((np.roll(u, -int(round(0.05/(2*np.pi/N))))-u)**2))
print('eps %.4f ; Pi(K=100..200) Burgers' % eps, PiU[99:200:50], ' surrogate mean', PiG.mean(0)[99:200:50], 'std', PiG.std(0)[99:200:50])
print('Pi max', PiU.max(), 'Burgers at K=20', PiU[19])
fig, ax = plt.subplots(1, 3, figsize=(11, 3.2))
ax[0].plot(x, u, 'k-', label='Burgers'); ax[0].plot(x, surrogate().__class__ and np.fft.ifft(surrogate()).real, 'r--', lw=0.8, label='random phases'); ax[0].set_ylim(-1.9, 1.0); ax[0].set_xlabel('$x$ (m)'); ax[0].set_ylabel('$u$ (m/s)'); ax[0].legend(loc='lower right')
ax[1].semilogx(rU, S3U, 'k-', label='Burgers'); ax[1].semilogx(rG, S3G.mean(0), 'r--', label='random phases (mean)'); ax[1].fill_between(rG, S3G.mean(0)-S3G.std(0), S3G.mean(0)+S3G.std(0), color='r', alpha=0.2, lw=0)
ax[1].set_xlabel('$r$ (m)'); ax[1].set_ylabel(r'$S_3(r)$ (m$^3$/s$^3$)'); ax[1].legend(loc='lower left')
K = np.arange(1, len(PiU)+1); ax[2].semilogx(K, PiU, 'k-', label='Burgers'); ax[2].semilogx(K, PiG.mean(0), 'r--', label='random phases (mean)'); ax[2].fill_between(K, PiG.mean(0)-PiG.std(0), PiG.mean(0)+PiG.std(0), color='r', alpha=0.2, lw=0)
ax[2].set_xlabel(r'$\kappa$ (rad/m)'); ax[2].set_ylabel(r'flux $\Pi(\kappa)$ (m$^3$/s$^3$)'); ax[2].legend(loc='center right')
fig.tight_layout(); save(fig, 'ch13_more4_gauss', params=dict(N=N, nu=nu, t=T, surrogates=200))
