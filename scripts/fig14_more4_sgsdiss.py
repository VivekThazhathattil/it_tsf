"""ch14 more4: filtered-Burgers energy budget; SGS dissipation Pi_Delta(Delta) of a Burgers field with shocks; backscatter fraction."""
from figstyle import *
N, nu, dt = 4096, 2e-3, 5e-4
x = 2*np.pi*np.arange(N)/N; k = np.fft.fftfreq(N, 1/N); kd = np.abs(k) < N/3
def nl(uh): u = np.fft.ifft(uh).real; return -0.5j*k*np.fft.fft(u*u)*kd
def burgers_field(T=2.0, seed=3, extra=None):
    rng = np.random.default_rng(seed); amp = np.where((np.abs(k) > 0) & (np.abs(k) <= 8), 1/np.maximum(np.abs(k), 1), 0)
    uh = amp*np.exp(2j*np.pi*rng.random(N)); uh = (uh+np.conj(uh[(-np.arange(N)) % N]))/2; uh *= 0.7/np.std(np.fft.ifft(uh).real)
    E = np.exp(-nu*k**2*dt/2); n = int(round(T/dt)); snaps = {}
    for i in range(n+1):
        if extra is not None and i in extra: snaps[i] = uh.copy()
        k1 = nl(uh); a = E*(uh+dt/2*k1); k2 = nl(a); b = E*uh+dt/2*k2; k3 = nl(b); c = E**2*uh+dt*E*k3; k4 = nl(c); uh = E**2*uh+dt/6*(E**2*k1+2*E*(k2+k3)+k4)
    return uh, snaps
def gfilt(Delta, kind='gauss'):
    if kind == 'gauss': return np.exp(-k**2*Delta**2/24)
    if kind == 'box': return np.sinc(k*Delta/(2*np.pi))
    if kind == 'sharp': return (np.abs(k) <= np.pi/Delta).astype(float)
def sgs(uh, Delta, kind='gauss'):
    G = gfilt(Delta, kind); ub = np.fft.ifft(G*uh).real; u = np.fft.ifft(uh).real
    ubx = np.fft.ifft(1j*k*G*uh).real; u2b = np.fft.ifft(G*np.fft.fft(u*u)).real; tau = u2b-ub**2
    return ub, ubx, tau, -0.5*tau*ubx
if __name__ == '__main__':
    T0 = 2.0; i0 = int(round(T0/dt)); uh, snaps = burgers_field(T0+dt, extra={i0-1, i0, i0+1}); uh0 = snaps[i0]
    ux = np.fft.ifft(1j*k*uh0).real; eps = nu*np.mean(ux**2); print('eps = nu<u_x^2> = %.5f ; max|u|=%.3f' % (eps, np.abs(np.fft.ifft(uh0).real).max()))
    D0 = 0.3; G = gfilt(D0)
    en = lambda h: 0.5*np.mean(np.fft.ifft(G*h).real**2)
    dEdt = (en(snaps[i0+1])-en(snaps[i0-1]))/(2*dt); ub, ubx, tau, Pi = sgs(uh0, D0)
    print('budget Delta=%.2f: d<u^2/2>/dt = %.6f ; -nu<ub_x^2> - <Pi> = %.6f ( -nu<ub_x^2> = %.6f, <Pi>=%.6f)' % (D0, dEdt, -nu*np.mean(ubx**2)-np.mean(Pi), -nu*np.mean(ubx**2), np.mean(Pi)))
    Ds = np.logspace(-2.3, 0.4, 36); R = []
    for D in Ds:
        ub, ubx, tau, Pi = sgs(uh0, D); R.append((nu*np.mean(ubx**2)/eps, np.mean(Pi)/eps, np.mean(Pi < 0), -np.sum(Pi[Pi < 0])/np.sum(Pi[Pi > 0])))
    R = np.array(R)
    for D in (0.005, 0.02, 0.05, 0.1, 0.3, 1.0, 2.0):
        ub, ubx, tau, Pi = sgs(uh0, D); print('Delta %.3f: resolved diss %.3f eps, SGS <Pi> %.3f eps, sum %.3f, frac(Pi<0) %.3f, backscatter/forward %.3f, min tau %.2e' % (D, nu*np.mean(ubx**2)/eps, np.mean(Pi)/eps, nu*np.mean(ubx**2)/eps+np.mean(Pi)/eps, np.mean(Pi < 0), -np.sum(Pi[Pi < 0])/np.sum(Pi[Pi > 0]), tau.min()))
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.3))
    ax[0].semilogx(Ds, R[:, 0], 'k-', label=r'resolved $\nu\langle\overline{u}_x^2\rangle/\varepsilon$'); ax[0].semilogx(Ds, R[:, 1], 'r--', label=r'SGS $\langle\Pi_\Delta\rangle/\varepsilon$'); ax[0].semilogx(Ds, R[:, 0]+R[:, 1], 'b-.', label='sum')
    ax[0].set_ylim(0, 1.5); ax[0].set_xlabel(r'filter width $\Delta$ (m)'); ax[0].set_ylabel('fraction of the total dissipation'); ax[0].legend(loc='upper center', fontsize=8)
    ax[1].semilogx(Ds, R[:, 2], 'k-', label=r'fraction of $x$ with $\Pi_\Delta<0$'); ax[1].semilogx(Ds, R[:, 3], 'r--', label='backscatter / forward energy'); ax[1].set_xlabel(r'filter width $\Delta$ (m)'); ax[1].set_ylabel('fraction'); ax[1].set_ylim(0, 1.2); ax[1].legend(loc='upper center', fontsize=8)
    fig.tight_layout(); save(fig, 'ch14_more4_sgsdiss', params=dict(N=N, nu=nu, t=T0))
