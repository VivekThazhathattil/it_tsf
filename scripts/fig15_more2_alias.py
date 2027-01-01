"""Pseudo-spectral Burgers: aliasing, 2/3 rule, 3/2 padding (ch15 more2)."""
from figstyle import *
def run(N, nu, T, mode, dt=2e-3):
    k = np.fft.fftfreq(N, 1/N); x = 2*np.pi*np.arange(N)/N; M = 3*N//2
    u = np.sin(x)+0.5*np.sin(2*x+1); U = np.fft.fft(u)
    def nl(U):
        if mode == 'pad':
            Up = np.zeros(M, complex); h = N//2; Up[:h] = U[:h]; Up[-h:] = U[-h:]   # drop Nyquist
            up = np.fft.ifft(Up)*(M/N); q = np.fft.fft(up*up)/M*N
            Q = np.zeros(N, complex); Q[:h] = q[:h]; Q[-h:] = q[-h:]; return -0.5j*k*Q
        q = np.fft.fft(np.fft.ifft(U).real**2)
        if mode == '23': q = q*(np.abs(k) <= N//3); 
        return -0.5j*k*q
    def rhs(U): return nl(U)-nu*k**2*U
    n = int(round(T/dt)); En = []
    for i in range(n):
        a = rhs(U); b = rhs(U+dt*a/2); c = rhs(U+dt*b/2); d = rhs(U+dt*c); U = U+dt*(a+2*b+2*c+d)/6
        if mode == '23': U[np.abs(k) > N//3] = 0
        if i % 20 == 0: En.append((i*dt, 0.5*np.sum(np.abs(U)**2)/N**2))
        if not np.isfinite(U).all() or np.abs(U).max() > 1e6: break
    return x, np.fft.ifft(U).real, U, np.array(En)
nu, T = 4e-3, 3.0; Tsnap = 1.9
ref = run(2048, nu, T, '23', dt=5e-4); Er = ref[3]; refs = run(2048, nu, Tsnap, '23', dt=5e-4)
Eref = lambda: None
fig, ax = plt.subplots(1, 3, figsize=(10.5, 3.0))
res = {}
for mode, c, ls, lab in [('none', 'r', '--', 'no dealiasing'), ('23', 'b', '-.', r'2/3 rule'), ('pad', 'g', ':', r'3/2 padding')]:
    x, u, U, En = run(64, nu, T, mode); res[mode] = run(64, nu, Tsnap, mode)
    ax[0].plot(En[:, 0], En[:, 1], c, ls=ls, label=lab)
    kk = np.arange(1, 33); ax[2].loglog(kk, (np.abs(res[mode][2][kk])/64)**2, c, ls=ls, label=lab)
    err = np.sqrt(np.mean((np.interp(x, ref[0], ref[1])-u)**2)); print(mode, 'rms err vs ref', err, 'final energy', En[-1], 'ref', Er[-1])
for m_ in res: print('snapshot rms err', m_, np.sqrt(np.mean((np.interp(res[m_][0], refs[0], refs[1])-res[m_][1])**2)), 'E', 0.5*np.sum(np.abs(res[m_][2])**2)/64**2, 'ref E', 0.5*np.sum(np.abs(refs[2])**2)/2048**2)
ax[0].plot(Er[:, 0], Er[:, 1], 'k', label='reference $N=2048$'); ax[0].set_xlabel('$t$'); ax[0].set_ylabel(r'$\frac{1}{2}\langle u^2\rangle$'); ax[0].legend(fontsize=8); ax[0].set_yscale('log')
for mode, c, ls in [('none', 'r', '--'), ('23', 'b', '-.'), ('pad', 'g', ':')]: ax[1].plot(res[mode][0], res[mode][1], c, ls=ls)
ax[1].plot(refs[0], refs[1], 'k'); ax[1].set_xlim(2.4, 3.9); ax[1].set_xlabel('$x$'); ax[1].set_ylabel('$u$')
kr = np.arange(1, 33); ax[2].loglog(kr, (np.abs(refs[2][kr])/2048)**2, 'k', label='reference')
ax[2].set_xlabel('wavenumber $k$'); ax[2].set_ylabel(r'$|\hat u_k|^2$'); ax[2].legend(fontsize=8, loc='lower left')
fig.tight_layout(); save(fig, 'ch15_more2_alias', params=dict(nu=nu, T=T, N=64))
