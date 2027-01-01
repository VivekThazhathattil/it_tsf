"""wk3 item 29: when do two co-rotating Gaussian vortices merge? 2-D pseudo-spectral Navier-Stokes (vorticity form), scan of the separation d/sigma; check of the second-moment law dM2/dt=4 nu Gamma."""
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
N, Lb = 128, 2*np.pi; x = np.arange(N)*Lb/N; X, Y = np.meshgrid(x, x, indexing='ij'); dA = (Lb/N)**2
k = np.fft.fftfreq(N, 1/N); KX, KY = np.meshgrid(k, k, indexing='ij'); K2 = KX**2 + KY**2; K2i = np.where(K2 == 0, 0, 1/np.where(K2 == 0, 1, K2))
mask = (np.abs(KX) < N/3) & (np.abs(KY) < N/3); nu = 5e-5; sig = 0.2; w0 = 1.0; Gam = 2*np.pi*sig**2*w0
def vort(d):
    w = np.zeros((N, N))
    for sgn in (-1, 1):
        for ix in (-1, 0, 1):
            for iy in (-1, 0, 1):
                w += w0*np.exp(-((X - np.pi - sgn*d/2 + ix*Lb)**2 + (Y - np.pi + iy*Lb)**2)/(2*sig**2))
    return w
def rhs(wh):
    ph = wh*K2i; u = np.fft.ifft2(1j*KY*ph).real; v = np.fft.ifft2(-1j*KX*ph).real
    return -np.fft.fft2(u*np.fft.ifft2(1j*KX*wh).real + v*np.fft.ifft2(1j*KY*wh).real)*mask - nu*K2*wh
R2 = (X - np.pi)**2 + (Y - np.pi)**2
def run(d, T, dt=0.05):
    wh = np.fft.fft2(vort(d)); ic = N//2; tm, rr, m2 = [], [], []
    for i in range(int(round(T/dt)) + 1):
        if i % 10 == 0:
            w = np.fft.ifft2(wh).real; tm.append(i*dt); rr.append(w[ic, ic]/w.max()); m2.append((np.sum(w*R2)*dA, w.sum()*dA, w.max()))
        k1 = rhs(wh); k2 = rhs(wh + .5*dt*k1); k3 = rhs(wh + .5*dt*k2); k4 = rhs(wh + dt*k3); wh = wh + dt/6*(k1 + 2*k2 + 2*k3 + k4)
    return np.array(tm), np.array(rr), np.array(m2)
T = 130.; ds = np.array([0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8]); tmerge, rfin, per = [], [], []
for d in ds:
    tm, rr, m2 = run(d, T); ok = np.where(rr > 0.98)[0]; tmerge.append(tm[ok[0]] if len(ok) else np.nan); rfin.append(rr[-1]); per.append(np.pi*d**2/(sig**2*w0))
    pred = m2[0, 0] + 4*nu*m2[0, 1]*T
    print('d/sigma %.1f  t_merge %.1f  period %.1f  centre/max(T) %.3f  M2(0) %.4f M2(T) %.4f predicted %.4f  Gamma(0) %.4f Gamma(T) %.4f  wmax(T) %.3f' % (d/sig, tmerge[-1], per[-1], rr[-1], m2[0, 0], m2[-1, 0], pred, m2[0, 1], m2[-1, 1], m2[-1, 2]), flush=True)
tmerge, rfin, per = map(np.array, (tmerge, rfin, per))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.2))
ax[0].plot(ds/sig, tmerge, 'ko-', label='merging time'); ax[0].plot(ds/sig, per, 'r--s', label='one rotation period'); ax[0].axhline(T, color='b', ls='-.', lw=1, label='end of run')
ax[0].set_xlabel(r'$d/\sigma$'); ax[0].set_ylabel('time'); ax[0].legend(fontsize=8, loc='upper left')
ax[1].semilogy(ds/sig, rfin, 'ko-'); ax[1].axhline(0.98, color='r', ls='--', lw=1); ax[1].set_xlabel(r'$d/\sigma$'); ax[1].set_ylabel(r'$\omega_{\rm mid}/\omega_{\max}$ at $t=130$')
fig.tight_layout(); fs.save(fig, 'ch30_wk_mergetime', params=dict(N=N, nu=nu, sigma=sig, T=T))
