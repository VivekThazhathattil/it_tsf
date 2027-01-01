"""Internal gravity waves: omega = N kx/|k|; Gaussian wave packet evolved by Fourier superposition, centroid vs analytic group velocity."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, matplotlib.pyplot as plt
N = 0.01; k0 = np.array([2*np.pi/100, 2*np.pi/100])  # kx, kz (rad/m): lambda_x=lambda_z=100 m
L = 2000.; n = 512; x = np.linspace(-L/2, L/2, n, endpoint=False); X, Z = np.meshgrid(x, x, indexing='ij')
sig = 120.
psi0 = np.exp(-(X**2+Z**2)/(2*sig**2))*np.exp(1j*(k0[0]*X+k0[1]*Z))
kk = 2*np.pi*np.fft.fftfreq(n, x[1]-x[0]); KX, KZ = np.meshgrid(kk, kk, indexing='ij'); K = np.hypot(KX, KZ); K[0, 0] = 1
om = N*KX/K
def at(t): return np.fft.ifft2(np.fft.fft2(psi0)*np.exp(-1j*om*t))
kmag = np.hypot(*k0); cg = N*k0[1]/kmag**3*np.array([k0[1], -k0[0]]); cp = N*k0[0]/kmag**2*k0
print('omega/N=%.3f period=%.0f s  cg=(%.4f,%.4f) m/s |cg|=%.4f  cp.cg=%.2e' % (k0[0]/kmag, 2*np.pi/(N*k0[0]/kmag), *cg, np.hypot(*cg), cp@cg))
T = 6000.; cen = []
for t in [0, T/2, T]:
    a = np.abs(at(t))**2; cen.append((np.sum(a*X)/a.sum(), np.sum(a*Z)/a.sum())); print('t=%d centroid=(%.1f,%.1f) expected (%.1f,%.1f)' % (t, *cen[-1], cg[0]*t, cg[1]*t))
fig, ax = plt.subplots(1, 2, figsize=(8.6, 3.5))
th = np.linspace(0, 90, 200); ax[0].plot(th, np.cos(np.radians(th)), 'k'); ax[0].set_xlabel(r'wave-vector angle $\alpha$ to horizontal (deg)'); ax[0].set_ylabel(r'$\omega/N=\cos\alpha$')
ax[0].plot([45], [np.cos(np.pi/4)], 'ro')
for t, c, ls in zip([0, T], 'kr', ['-', '--']):
    f = np.real(at(t)); ax[1].contour(X, Z, np.abs(at(t)), levels=[0.5], colors=c, linestyles=ls)
ax[1].plot([0, cg[0]*T], [0, cg[1]*T], 'b-', lw=1)
ax[1].set_xlim(-400, 800); ax[1].set_ylim(-700, 300); ax[1].set_aspect('equal'); ax[1].set_xlabel(r'$x$ (m)'); ax[1].set_ylabel(r'$z$ (m)')
ax[1].annotate('', xy=(cg[0]*T*0.98, cg[1]*T*0.98), xytext=(0, 0), arrowprops=dict(arrowstyle='->', color='b')); ax[1].text(230, -90, r'$\mathbf{c}_g\,t$', color='b')
fig.tight_layout(); fs.save(fig, 'ch31_more4_iwaves', source_data=['analytic + FFT'], params=dict(N=N, k0=list(k0), sigma=sig, T=T))
