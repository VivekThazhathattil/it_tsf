"""Dynamic procedure on 1-D Burgers turbulence: pointwise C=L M/(M M) can be negative; averaging and clipping (ch14 more3)."""
from figstyle import *
N = 8192; nu = 5e-4; T = 1.5; rng = np.random.default_rng(5)
k = np.fft.rfftfreq(N, 1/N); x = 2*np.pi*np.arange(N)/N
a = np.where((k > 0) & (k <= 12), k**-1.0, 0)*np.exp(2j*np.pi*rng.random(len(k))); u0 = np.fft.irfft(a, n=N); u0 /= u0.std()
def dns():
    mask = k <= N/3; uh = np.fft.rfft(u0); dt = 2e-4; n = int(T/dt); L = -nu*k**2; E1 = np.exp(L*dt/2); E2 = E1**2
    nl = lambda w: -0.5j*k*np.fft.rfft(np.fft.irfft(w, n=N)**2)*mask
    for _ in range(n):
        A = nl(uh); B = nl(E1*(uh+dt/2*A)); C = nl(E1*uh+dt/2*B); D = nl(E2*uh+dt*E1*C); uh = E2*uh+dt/6*(E2*A+2*E1*(B+C)+D)
    return np.fft.irfft(uh, n=N)
G = lambda D: np.exp(-D**2*k**2/24); fl = lambda f, D: np.fft.irfft(np.fft.rfft(f)*G(D), n=N)
dx_ = lambda f: np.fft.irfft(1j*k*np.fft.rfft(f), n=N)
def box(f, w): return np.real(np.fft.ifft(np.fft.fft(f)*np.fft.fft(np.roll(np.r_[np.ones(w), np.zeros(N-w)], -w//2)))/w)
if __name__ == '__main__':
    u = dns(); print('rms', u.std(), 'dissip', nu*np.mean(dx_(u)**2))
    D = 0.05; DT = 2*D; al2 = 1+4
    ub = fl(u, D); uh_ = fl(ub, DT); tau = fl(u*u, D)-ub**2
    L = fl(ub*ub, DT)-uh_**2; L -= L.mean(); s = lambda f: np.abs(dx_(f))*dx_(f)
    M = -2*D**2*(al2*s(uh_)-fl(s(ub), DT)); M -= 0*M.mean()
    Cp = L*M/(M*M+1e-30); Cg = np.mean(L*M)/np.mean(M*M)
    # true optimum C for mean-removed tau
    tm = tau-tau.mean(); Sm = -2*D**2*s(ub); Ctrue = np.mean(tm*Sm)/np.mean(Sm*Sm)
    print('global C %.3f   a-priori optimum %.3f' % (Cg, Ctrue))
    print('Delta*max|ub_x|', D*np.abs(dx_(ub)).max(), 'nu/D^2/|ub_x| median', np.median(nu/(D**2*np.abs(dx_(ub))+1e-30)))
    nT = lambda C: C*D**2*np.abs(dx_(ub))
    print('frac C<0 pointwise %.3f' % np.mean(Cp < 0), 'frac nu+nuT<0 (C=Cp) %.3f' % np.mean(nu+nT(Cp) < 0), 'std/mean C', Cp.std()/Cg)
    out = {}
    for w in (1, 33, 129, 513):
        num = box(L*M, w) if w > 1 else L*M; den = box(M*M, w) if w > 1 else M*M; Cw = num/(den+1e-30)
        out[w] = Cw; print('window', w, 'dx units', w*2*np.pi/N/D, 'Delta: frac C<0 %.3f  frac nu+nuT<0 %.3f  min %.2f max %.2f' % (np.mean(Cw < 0), np.mean(nu+nT(Cw) < 0), Cw.min(), Cw.max()))
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.4))
    for (w, c, ls) in ((1, 'k', '-'), (129, 'r', '--'), (513, 'b', '-.')):
        h, e = np.histogram(out[w], bins=120, range=(-0.5, 1.0), density=True); ax[0].semilogy(0.5*(e[1:]+e[:-1]), h+1e-4, color=c, ls=ls, label='averaging window = %.0f$\\Delta$' % (w*2*np.pi/N/D) if w > 1 else 'pointwise')
    ax[0].axvline(0, color='g', ls=':'); ax[0].set_xlabel('dynamic coefficient $C$'); ax[0].set_ylabel('probability density'); ax[0].legend(loc='upper right', fontsize=7)
    xs = x[np.argmax(np.abs(dx_(ub)))]; s_ = np.abs(x-xs) < 0.35; ax[1].plot(x[s_], ub[s_], 'k-', label=r'$\overline{u}$'); ax[1].plot(x[s_], out[1][s_], 'r--', lw=0.7, label=r'$C$ (pointwise)'); ax[1].plot(x[s_], out[129][s_], 'b-.', label=r'$C$ (window $2\Delta$)'); ax[1].axhline(0, color='g', ls=':'); ax[1].set_ylim(-1.5, 3)
    ax[1].set_xlabel('$x$'); ax[1].set_ylabel('velocity, scaled coefficient'); ax[1].legend(loc='upper right', fontsize=7)
    save(fig, 'ch14_more3_dynneg', params=dict(N=N, nu=nu, T=T, Delta=D))
