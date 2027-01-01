"""Grid convergence of central-difference Burgers (DNS-type) and of Smagorinsky Burgers LES with fixed Delta/h vs fixed Delta (ch15 more2)."""
from figstyle import *
def fd(N, nu, T, cs=0.0, Delta=0.0, dt=None):
    h = 2*np.pi/N; x = h*np.arange(N); u = np.sin(x)
    dt = dt or min(2e-3, 0.2*h*h/max(nu, 1e-12)/ (1+ (cs*Delta)**2*50/nu if cs else 1)) if False else (dt or 2e-3)
    def rhs(u):
        c = -(1/3)*((np.roll(u, -1)**2-np.roll(u, 1)**2)/(2*h)+u*(np.roll(u, -1)-np.roll(u, 1))/(2*h))
        ux = (np.roll(u, -1)-u)/h                      # at j+1/2
        nuf = nu+(cs*Delta)**2*np.abs(ux) if cs else nu
        flux = nuf*ux; return c+(flux-np.roll(flux, 1))/h
    for i in range(int(round(T/dt))):
        a = rhs(u); b = rhs(u+dt*a/2); c = rhs(u+dt*b/2); d = rhs(u+dt*c); u = u+dt*(a+2*b+2*c+d)/6
    return h, u
def gmax(u, h): return np.max(np.abs((np.roll(u, -1)-np.roll(u, 1))/(2*h)))
nu, T = 0.05, 1.5
Ns = [16, 32, 64, 128, 256, 512, 1024]; Q = []
for N in Ns: h, u = fd(N, nu, T, dt=(1e-3 if N <= 512 else 2e-4)); Q.append(gmax(u, h))
# reference: spectral N=1024
def spec(N, nu, T, dt=2e-4):
    k = np.fft.fftfreq(N, 1/N); x = 2*np.pi*np.arange(N)/N; U = np.fft.fft(np.sin(x)); m = np.abs(k) <= N//3
    rhs = lambda U: -0.5j*k*np.fft.fft(np.fft.ifft(U).real**2)*m-nu*k**2*U
    for i in range(int(round(T/dt))):
        a = rhs(U); b = rhs(U+dt*a/2); c = rhs(U+dt*b/2); d = rhs(U+dt*c); U = U+dt*(a+2*b+2*c+d)/6
    return np.max(np.abs(np.fft.ifft(1j*k*U).real))
Qref = spec(512, nu, T, dt=5e-4); Q = np.array(Q)
print('Q', Q, 'ref', Qref)
p = [np.log((Q[i]-Q[i-1])/(Q[i+1]-Q[i]))/np.log(2) for i in range(1, len(Q)-1)]; print('observed order', p)
Qex = Q[-1]+(Q[-1]-Q[-2])/(2**p[-1]-1); print('Richardson extrapolated', Qex, ' error of finest', Q[-1]-Qref, 'GCI fine (Fs=1.25)', 1.25*abs((Q[-1]-Q[-2])/Q[-1])/(2**p[-1]-1))
err = np.abs(Q-Qref)
# LES
nu2, T2, cs = 1e-3, 1.5, 0.17
QA = []; QB = []; NsL = [16, 32, 64, 128, 256]
for N in NsL:
    h = 2*np.pi/N; hh, u = fd(N, nu2, T2, cs=cs, Delta=2*h, dt=1e-3); QA.append(gmax(u, hh))
    hh, u = fd(N, nu2, T2, cs=cs, Delta=0.5, dt=1e-3); QB.append(gmax(u, hh))
QDNS = spec(1024, nu2, T2, dt=2e-4); print('LES A (Delta=2h)', QA, 'B (Delta=0.5)', QB, 'DNS ref (nu=1e-3)', QDNS)
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.0)); h_ = 2*np.pi/np.array(Ns)
ax[0].loglog(h_, err, 'ko-', label=r'error $|Q_h-Q_{\rm ref}|$'); ax[0].loglog(h_, err[-1]*(h_/h_[-1])**2, 'r--', lw=0.8, label=r'slope 2')
ax[0].set_xlabel('$h$'); ax[0].set_ylabel(r'error in $\max|u_x|$'); ax[0].legend(fontsize=8)
hL = 2*np.pi/np.array(NsL)
ax[1].semilogx(hL, QA, 'rs--', label=r'$\Delta=2h$ (fixed ratio)'); ax[1].semilogx(hL, QB, 'bo-.', label=r'$\Delta=0.5$ (fixed)'); ax[1].axhline(QDNS, color='k', ls=':', label='DNS')
ax[1].set_xlabel('$h$'); ax[1].set_ylabel(r'$\max|\partial_x\overline{u}|$'); ax[1].legend(fontsize=8)
fig.tight_layout(); save(fig, 'ch15_more2_gci', params=dict(nu=nu, T=T, nu2=nu2, cs=cs))
