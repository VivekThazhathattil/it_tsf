"""Viscous Burgers u_t+u u_x=nu u_xx, u0=sin x: under-resolution pile-up and dissipative anomaly (ch13 more3)."""
from figstyle import *
def run(N, nu, T, dt=None, dealias=True):
    x = 2*np.pi*np.arange(N)/N; k = np.fft.rfftfreq(N, 1/N); u = np.fft.rfft(np.sin(x))
    mask = (k <= N/3) if dealias else np.ones_like(k, bool)
    dt = dt or min(0.4*(2*np.pi/N), 0.01); n = int(round(T/dt)); dt = T/n
    L = -nu*k**2; E1 = np.exp(L*dt/2); E2 = E1**2
    nl = lambda uh: -0.5j*k*np.fft.rfft(np.fft.irfft(uh, n=N)**2)*mask
    for _ in range(n):
        a = nl(u); b = nl(E1*(u+dt/2*a)); c = nl(E1*u+dt/2*b); d = nl(E2*u+dt*E1*c)
        u = E2*u+dt/6*(E2*a+2*E1*(b+c)+d)
    return x, u, k
def stats(u, k, N, nu):
    uh = u/N; w = np.where((k == 0) | (k == N/2), 1, 2)
    en = 0.5*np.sum(w*np.abs(uh)**2); eps = nu*np.sum(w*k**2*np.abs(uh)**2); return en, eps
if __name__ == '__main__':
    T = 3.0; nu = 0.005; Nref = 4096
    xr, ur, kr = run(Nref, nu, T); enr, epsr = stats(ur, kr, Nref, nu); print('ref', enr, epsr, 'sawtooth', np.pi**2/(3*(1+T)**3))
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.4)); styles = [('r', '--'), ('b', '-.'), ('g', ':')]
    Er = np.abs(ur/Nref)**2; ax[0].loglog(kr[1:600], Er[1:600], 'k-', label='$N=4096$')
    for N, (c, ls) in zip((24, 48, 96), styles):
        x, u, k = run(N, nu, T); en, eps = stats(u, k, N, nu); print(N, 'kmax*eta', end=' ')
        eta = (nu**3/epsr)**0.25; print((N/3)*eta, 'eps', eps, 'ratio', eps/epsr)
        ax[0].loglog(k[1:], np.abs(u/N)[1:]**2, color=c, ls=ls, label='$N=%d$ ($\\kappa_{\\max}\\eta=%.2f$)' % (N, N/3*eta))
    ax[0].set_ylim(1e-12, 1); ax[0].set_xlabel(r'wavenumber $\kappa$'); ax[0].set_ylabel(r'$|\hat u_\kappa|^2$'); ax[0].legend(loc='upper right')
    nus = np.array([0.04, 0.02, 0.01, 0.005, 0.0025, 0.00125]); ep = []
    for nn in nus:
        N = 2048; xx, uu, kk = run(N, nn, T); ep.append(stats(uu, kk, N, nn)[1])
    print(list(zip(nus, ep)))
    ax[1].semilogx(nus, ep, 'ko-', label='DNS'); ax[1].axhline(0.046507, color='r', ls='--', label=r'$(\Delta u)^3/24\pi$ (inviscid shock)')
    ax[1].set_xlabel(r'viscosity $\nu$'); ax[1].set_ylabel(r'$\varepsilon=\nu\langle u_x^2\rangle$ at $t=3$'); ax[1].set_ylim(0, 0.09); ax[1].legend(loc='lower right')
    save(fig, 'ch13_more3_burgers', params=dict(T=T, nu=nu, Nref=Nref))
