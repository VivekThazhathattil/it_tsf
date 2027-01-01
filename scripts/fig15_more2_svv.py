"""Pseudo-spectral Burgers with hyperviscosity / spectral vanishing viscosity (ch15 more2)."""
from figstyle import *
N = 128; nu = 1e-3; T = 2.0
def run(N, nu, T, damp, dt=4e-4):
    k = np.fft.fftfreq(N, 1/N); x = 2*np.pi*np.arange(N)/N; m = np.abs(k) <= N//3; U = np.fft.fft(np.sin(x)+0.5*np.sin(2*x+1))*m
    D = nu*k**2+damp(k)
    rhs = lambda U: -0.5j*k*np.fft.fft(np.fft.ifft(U).real**2)*m-D*U
    for i in range(int(round(T/dt))):
        a = rhs(U); b = rhs(U+dt*a/2); c = rhs(U+dt*b/2); d = rhs(U+dt*c); U = U+dt*(a+2*b+2*c+d)/6
    return x, np.fft.ifft(U).real, U
km = N//3
none = lambda k: 0*k
hyper = lambda k: 0.5*(1.0/km)*km**2*(np.abs(k)/km)**8      # nu_4 k^8: damping rate 0.5*u/kmax * kmax^2... = 0.5 km at kmax (u~1)
def svv(k):
    kc = np.sqrt(km); q = np.where(np.abs(k) > kc, np.exp(-((km-np.abs(k))/np.maximum(np.abs(k)-kc, 1e-9))**2), 0.0)
    return (1.0/km)*0.5*q*k**2*0+ 0.5*(1.0/km)*q*k**2
res = {}
for nm, f in [('plain', none), ('hyper', hyper), ('svv', svv)]: res[nm] = run(N, nu, T, f)
ref = run(2048, nu, T, none, dt=1e-4)
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.0))
for nm, c, ls, lab in [('plain', 'r', '--', r'$\nu$ only'), ('hyper', 'b', '-.', 'hyperviscosity $k^{8}$'), ('svv', 'g', ':', 'SVV')]:
    ax[0].plot(res[nm][0], res[nm][1], c, ls=ls, label=lab)
    e = np.sqrt(np.mean((np.interp(res[nm][0], ref[0], ref[1])-res[nm][1])**2)); print(nm, 'rms err', e, 'max|u|', np.abs(res[nm][1]).max(), 'min u', res[nm][1].min())
    kk = np.arange(1, 43); ax[1].loglog(kk, (np.abs(res[nm][2][kk])/N)**2, c, ls=ls)
ax[0].plot(ref[0], ref[1], 'k', lw=0.8, label=r'$N=2048$'); ax[0].set_xlim(2.0, 4.6); ax[0].set_xlabel('$x$'); ax[0].set_ylabel('$u$'); ax[0].legend(fontsize=7.5, loc='upper right')
kk = np.arange(1, 43); ax[1].loglog(kk, (np.abs(ref[2][kk])/2048)**2, 'k', lw=0.8); ax[1].axvline(km, color='gray', ls=':'); ax[1].set_xlabel('$k$'); ax[1].set_ylabel(r'$|\hat u_k|^2$'); ax[1].set_ylim(1e-10, 1)
fig.tight_layout(); save(fig, 'ch15_more2_svv', params=dict(N=N, nu=nu, T=T))
