"""Forced homogeneous isotropic turbulence, pseudo-spectral (2/3 rule), constant-injection band forcing |k|<=2.5. Saves snapshots to cache/hit_N<N>.npz."""
import numpy as np, sys, scipy.fft as sf
N = int(sys.argv[1]); nu = float(sys.argv[2]); eps_in = 0.1; T = float(sys.argv[3]); dt = 0.02
fft3 = lambda a: sf.rfftn(a, workers=4); ifft3 = lambda a: sf.irfftn(a, s=(N, N, N), workers=4)
k1 = np.fft.fftfreq(N, 1/N); kz1 = np.fft.rfftfreq(N, 1/N); K = np.array(np.meshgrid(k1, k1, kz1, indexing='ij')); k2 = (K**2).sum(0); k2i = np.where(k2 == 0, 1, k2); kk = np.sqrt(k2)
mask = ((np.abs(K[0]) <= N//3) & (np.abs(K[1]) <= N//3) & (np.abs(K[2]) <= N//3)).astype(float); band = (kk <= 2.5)*(kk > 0)
wt = np.ones(len(kz1))*2; wt[0] = 1; wt[-1] = 1
rng = np.random.default_rng(7)
U = (rng.standard_normal((3, N, N, N//2+1))+1j*rng.standard_normal((3, N, N, N//2+1)))*np.exp(-(kk/3.0)**2)/np.maximum(kk, 1)
U = U*mask; U -= K*(np.sum(K*U, axis=0)/k2i); U[:, 0, 0, 0] = 0; U = np.array([fft3(ifft3(c)) for c in U])  # enforce Hermitian symmetry
U *= 0.5/np.sqrt(np.sum(wt*np.abs(U)**2)/N**6/2*2)
def rhs(U):
    u = [ifft3(c) for c in U]; om = [ifft3(1j*(K[(i+1) % 3]*U[(i+2) % 3]-K[(i+2) % 3]*U[(i+1) % 3])) for i in range(3)]
    c = np.array([fft3(u[1]*om[2]-u[2]*om[1]), fft3(u[2]*om[0]-u[0]*om[2]), fft3(u[0]*om[1]-u[1]*om[0])])*mask
    c -= K*(np.sum(K*c, axis=0)/k2i)
    Eb = 0.5*np.sum(wt*np.abs(U*band)**2)/N**6
    c += band*U*eps_in/(2*Eb)
    return c
E = np.exp(-nu*k2*dt/2); E2 = E*E; snaps = []; n = int(round(T/dt)); log = []
for i in range(n+1):
    t = i*dt
    if i % 25 == 0: log.append((t, 0.5*np.sum(wt*np.abs(U)**2)/N**6, nu*np.sum(wt*k2*np.abs(U)**2)/N**6))
    if t >= T-20 and i % 100 == 0: snaps.append(np.array([ifft3(c) for c in U]).astype(np.float32))
    if i == n: break
    a = dt*rhs(U); b = dt*rhs(E*(U+a/2)); c = dt*rhs(E*U+b/2); d = dt*rhs(E2*U+E*c)
    U = (E2*U+(E2*a+2*E*(b+c)+d)/6)*mask
np.savez('cache/hit_N%d.npz' % N, u=np.array(snaps), log=np.array(log), nu=nu); print('done', log[-1], len(snaps))
