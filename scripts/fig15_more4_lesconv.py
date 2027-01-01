"""ch15 more4: grid refinement in a Burgers LES: coupled filter width (Delta=2h) versus fixed Delta; Smagorinsky-type nu_T=(Cs Delta)^2|ubar_x|."""
from figstyle import *
from fig14_more4_sgsdiss import burgers_field, N as Nd, k as kd_, nu
Cs, T = 0.17, 1.5
uhD, _ = burgers_field(T)
def filt_dns(Delta): G = np.exp(-kd_**2*Delta**2/24); return np.fft.ifft(G*uhD).real
uh0D, _ = burgers_field(0.0)
def les(N, Delta, dtmax=2e-4):
    k = np.fft.fftfreq(N, 1/N); kdl = np.abs(k) < N/3; G = np.exp(-kd_**2*Delta**2/24)
    uh = np.fft.fft(np.fft.ifft(G*uh0D).real[::Nd//N])*kdl
    def rhs(uh):
        u = np.fft.ifft(uh).real; ux = np.fft.ifft(1j*k*uh).real; nuT = (Cs*Delta)**2*np.abs(ux)
        return (-0.5j*k*np.fft.fft(u*u)-nu*k**2*uh+1j*k*np.fft.fft(nuT*ux))*kdl
    h = 2*np.pi/N; dt = min(dtmax, 0.5*h**2/(2*nu+2*(Cs*Delta)**2*3)); n = int(np.ceil(T/dt)); dt = T/n
    for _ in range(n):
        a = rhs(uh); b = rhs(uh+dt/2*a); c = rhs(uh+dt/2*b); d = rhs(uh+dt*c); uh = uh+dt/6*(a+2*b+2*c+d)
    return np.fft.ifft(uh).real
def err(u, Delta): ref = filt_dns(Delta)[::Nd//len(u)]; return np.linalg.norm(u-ref)/np.linalg.norm(ref)
Ns = [32, 64, 128, 256, 512]; A = []; B = []; Bu = []
for N in Ns:
    h = 2*np.pi/N; uA = les(N, 2*h); A.append((2*h, err(uA, 2*h), 0.5*np.mean(uA**2)))
    uB = les(N, 0.4); B.append((0.4, err(uB, 0.4), 0.5*np.mean(uB**2))); Bu.append(uB)
    print('N=%d  coupled Delta=2h=%.3f: error vs filtered DNS %.4f ; fixed Delta=0.4: error %.4f' % (N, 2*h, A[-1][1], B[-1][1]))
for i in range(1, len(Ns)):
    a = Bu[i-1]; b = Bu[i]; d = np.linalg.norm(np.fft.ifft(np.fft.fft(b)[:len(a)//2].tolist()+[0]*0) if False else (np.fft.irfft(np.fft.rfft(b)[:len(a)//2+1]*len(a)/len(b), n=len(a)) - a))/np.linalg.norm(a); print('fixed Delta, N %d->%d: relative change (numerical error indicator) %.4f' % (Ns[i-1], Ns[i], d))
print('energy: DNS filtered at 0.4: %.5f ; LES fixed-Delta N=512: %.5f' % (0.5*np.mean(filt_dns(0.4)**2), B[-1][2]))
fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.3)); xg = 2*np.pi*np.arange(512)/512
ax[0].plot(xg, filt_dns(0.4)[::Nd//512], 'k-', label=r'filtered DNS ($\Delta=0.4$ m)')
for N, c, ls in ((32, 'r', '--'), (64, 'b', '-.'), (512, 'g', ':')): ax[0].plot(2*np.pi*np.arange(N)/N, Bu[Ns.index(N)], color=c, ls=ls, label='LES $N=%d$' % N)
ax[0].set_xlabel('$x$ (m)'); ax[0].set_ylabel(r'$\overline{u}$ (m/s)'); ax[0].set_ylim(-1.5, 1.9); ax[0].legend(loc='upper center', ncol=2, fontsize=7)
ax[1].semilogy(Ns, [a[1] for a in A], 'ko-', ms=4, label=r'coupled, $\Delta=2h$'); ax[1].semilogy(Ns, [b[1] for b in B], 'rs--', ms=4, label=r'fixed $\Delta=0.4$ m'); ax[1].set_xscale('log', base=2); ax[1].set_xlabel('number of grid points $N$'); ax[1].set_ylabel('relative error vs filtered DNS'); ax[1].legend(loc='lower left')
fig.tight_layout(); save(fig, 'ch15_more4_lesconv', params=dict(Cs=Cs, T=T, nu=nu, Ns=Ns))
