"""PS T2/T3: (a) isolated 2D triad (3,0),(0,4),(3,4); (b) decaying 2D turbulence: energy centroid and Z/E."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(__file__)); import figstyle as fs
import matplotlib.pyplot as plt
def grids(N):
    k1 = np.fft.fftfreq(N, 1/N); KX, KY = np.meshgrid(k1, k1, indexing='ij'); K2 = KX**2+KY**2; K2i = np.where(K2 == 0, 0, 1/np.where(K2 == 0, 1, K2)); return KX, KY, K2, K2i
def rhs_factory(N, nu, mask):
    KX, KY, K2, K2i = grids(N)
    def rhs(wh):
        ps = wh*K2i; ux = np.fft.ifft2(1j*KY*ps).real; uy = np.fft.ifft2(-1j*KX*ps).real
        wx = np.fft.ifft2(1j*KX*wh).real; wy = np.fft.ifft2(1j*KY*wh).real
        nl = np.fft.fft2(ux*wx+uy*wy)
        return (-nl-nu*K2*wh)*mask
    return rhs
def rk4(f, y, dt):
    a = f(y); b = f(y+.5*dt*a); c = f(y+.5*dt*b); d = f(y+dt*c); return y+dt/6*(a+2*b+2*c+d)
# (a) triad: Galerkin truncation to modes +-a,+-b,+-c with a+b=c; start with only a,b (c tiny)
N = 16; KX, KY, K2, K2i = grids(N); modes = [(3, 0), (0, 4), (3, 4)]
mask = np.zeros((N, N))
for m in modes: mask[m] = 1; mask[-m[0] % N, -m[1] % N] = 1
rng = np.random.default_rng(1); w0 = np.zeros((N, N), complex)
amp = {(3, 0): 1.0, (0, 4): 0.8, (3, 4): 1e-3}
for m, A in amp.items():
    ph = np.exp(1j*rng.uniform(0, 2*np.pi)); w0[m] = A*ph*N*N/2; w0[-m[0] % N, -m[1] % N] = np.conj(A*ph)*N*N/2
rhs = rhs_factory(N, 0.0, mask); dt = 1e-3; T = 40; n = int(T/dt)
t = np.arange(n+1)*dt; Em = np.zeros((n+1, 3)); wh = w0.copy()
def mode_E(wh): return np.array([2*abs(wh[m]/N**2)**2*K2i[m] for m in modes])
Em[0] = mode_E(wh)
for i in range(n): wh = rk4(rhs, wh, dt); Em[i+1] = mode_E(wh)
k2 = np.array([9., 16., 25.]); Etot = Em.sum(1); Z = (Em*k2).sum(1)
print('triad: energy drift', abs(Etot/Etot[0]-1).max(), 'enstrophy drift', abs(Z/Z[0]-1).max())
# transfer ratios early: dE_a:dE_b:dE_c ~ (k_b^2-k_c^2):(k_c^2-k_a^2):(k_a^2-k_b^2)
i = 400; d = (Em[i]-Em[0]); print('early dE', d, 'ratios/dE_b', d/d[1], 'theory', np.array([-9, 16, -7])/16)
# (b) decaying 2D turbulence
N = 128; KX, KY, K2, K2i = grids(N); Kc = np.sqrt(K2); kmax = N//3
mask = (np.abs(KX) < kmax)&(np.abs(KY) < kmax); nu = 5e-4
rng = np.random.default_rng(2); ph = np.exp(2j*np.pi*rng.random((N, N)))
amp = np.sqrt(np.exp(-(Kc/10.)**2)*Kc**2)/np.maximum(Kc, 1)  # smooth spectrum peaked near k~10
psh = amp*ph; w = -K2*psh*mask; w = np.fft.fft2(np.fft.ifft2(w).real)
ux = np.fft.ifft2(1j*KY*w*K2i).real; uy = np.fft.ifft2(-1j*KX*w*K2i).real; w *= 1/np.sqrt((ux**2+uy**2).mean())  # urms*sqrt2... normalise <|u|^2>=1
rhs = rhs_factory(N, nu, mask); wh = w; dt = 4e-3; Tend = 40; ns = int(Tend/dt)
kb = np.arange(1, kmax+1); idx = np.rint(Kc).astype(int)
def spec(wh):
    Eh = 0.5*K2i*np.abs(wh)**2/N**4; return np.bincount(idx.ravel(), Eh.ravel(), minlength=N)[:kmax+1]
ts = []; cen = []; zE = []; spectra = {}; snaps = [0, 5, 20, 40]
for i in range(ns+1):
    tt = i*dt
    if i % 50 == 0:
        E = spec(wh); ke = np.arange(len(E)); ts.append(tt); cen.append((ke*E).sum()/E.sum()); zE.append(((ke**2)*E).sum()/E.sum())
    for s in snaps:
        if abs(tt-s) < dt/2: spectra[s] = spec(wh)
    if i < ns: wh = rk4(rhs, wh, dt)
ts = np.array(ts); cen = np.array(cen); zE = np.array(zE)
print('centroid', cen[0], cen[-1], 'Z/E', zE[0], zE[-1], 'E0', spectra[0].sum(), 'E_end', spectra[40].sum(), 'Z0', (np.arange(kmax+1)**2*spectra[0]).sum(), 'Zend', (np.arange(kmax+1)**2*spectra[40]).sum())
fig, ax = plt.subplots(1, 3, figsize=(10.5, 3.1))
ax[0].plot(t, Em[:, 0]/Etot[0], 'k-', label=r'$|k|=3$'); ax[0].plot(t, Em[:, 1]/Etot[0], 'r--', label=r'$|k|=4$'); ax[0].plot(t, Em[:, 2]/Etot[0], 'b-.', label=r'$|k|=5$')
ax[0].set_xlabel('$t$'); ax[0].set_ylabel('$E_k/E(0)$'); ax[0].legend(loc='center right'); ax[0].text(.03, .9, '(a)', transform=ax[0].transAxes)
for j, s in enumerate(snaps):
    ax[1].loglog(np.arange(1, kmax+1), spectra[s][1:]+1e-30, color='krbc'[j], ls=fs.LS[j], label=f'$t={s}$')
ax[1].set_xlabel('$k$'); ax[1].set_ylabel('$E(k)$'); ax[1].set_ylim(1e-9, 1); ax[1].legend(loc='lower left'); ax[1].text(.03, .9, '(b)', transform=ax[1].transAxes)
ax[2].plot(ts, cen/cen[0], 'k-', label=r'$\bar k_E/\bar k_E(0)$'); ax[2].plot(ts, np.sqrt(zE/zE[0]), 'r--', label=r'$\sqrt{Z/E}$ relative')
ax[2].set_xlabel('$t$'); ax[2].set_ylabel('relative value'); ax[2].legend(); ax[2].text(.03, .05, '(c)', transform=ax[2].transAxes)
fig.subplots_adjust(wspace=0.42); print('triad Ec max',Em[:,2].max()/Etot[0],'Ea min',Em[:,0].min()/Etot[0],'Ea max',Em[:,0].max()/Etot[0],'Eb range',Em[:,1].min()/Etot[0],Em[:,1].max()/Etot[0]); print({s:(np.arange(kmax+1)*spectra[s]).sum()/spectra[s].sum() for s in snaps})
fs.save(fig, 'ch29_ps_2dtriad', params=dict(N=N, nu=nu, triad='(3,0),(0,4),(3,4)'))
# control: viscous decay without nonlinearity from the same initial spectrum
k = np.arange(kmax+1)
for s in (5, 20, 40):
    El = spectra[0]*np.exp(-2*nu*k**2*s); print('linear control t', s, 'centroid', (k*El).sum()/El.sum(), 'E', El.sum(), 'nonlin E(k<=3)/E0', spectra[s][:4].sum()/spectra[0].sum(), 'linear E(k<=3)/E0', El[:4].sum()/spectra[0].sum())
