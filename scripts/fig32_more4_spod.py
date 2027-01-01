"""POD vs SPOD vs DMD on a synthetic field of two stochastic travelling wave packets (complex OU amplitudes with different frequency and bandwidth)."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, matplotlib.pyplot as plt
nx, nt, dt = 128, 2**14, 0.1; x = np.linspace(0, 20, nx); rng = np.random.default_rng(7)
P = [dict(w=2.0, gam=0.10, k=2.0, x0=6., s=2.0, amp=1.0), dict(w=3.5, gam=0.30, k=3.5, x0=13., s=2.5, amp=0.7)]
def ou(w, gam):
    a = np.exp((-gam-1j*w)*dt); z = np.zeros(nt, complex); z[0] = (rng.standard_normal()+1j*rng.standard_normal())/np.sqrt(2)
    nz = (rng.standard_normal(nt)+1j*rng.standard_normal(nt))/np.sqrt(2)*np.sqrt(1-np.exp(-2*gam*dt))
    for i in range(1, nt): z[i] = a*z[i-1]+nz[i]
    return z
phi = []; X = np.zeros((nx, nt))
for p in P:
    f = p['amp']*np.exp(-(x-p['x0'])**2/(2*p['s']**2))*np.exp(1j*p['k']*x); phi.append(f/np.linalg.norm(f)); X += np.real(np.outer(f, ou(p['w'], p['gam'])))
X += 0.0; Xf = X - X.mean(1, keepdims=True)
# POD
U, s, Vt = np.linalg.svd(Xf, full_matrices=False); lam = s**2/nt; cum = np.cumsum(lam)/lam.sum()
print('POD energy fractions first 6:', np.round(lam[:6]/lam.sum(), 3), ' modes for 90%%: %d, 99%%: %d' % (np.searchsorted(cum, 0.9)+1, np.searchsorted(cum, 0.99)+1))
# SPOD (Welch): blocks of Nf samples, 50% overlap, Hann window
Nf = 512; step = Nf//2; nb = (nt-Nf)//step+1; win = np.hanning(Nf); fr = np.fft.rfftfreq(Nf, dt)*2*np.pi
Qh = np.zeros((nb, nx, Nf//2+1), complex)
for b in range(nb): Qh[b] = np.fft.rfft(Xf[:, b*step:b*step+Nf]*win, axis=1)/np.sqrt(Nf*dt/ (np.sum(win**2)/Nf))
sp = np.zeros((nb, fr.size)); modes = {}
for j in range(fr.size):
    A = Qh[:, :, j]; ev, V = np.linalg.eigh(A.conj() @ A.T / nb)  # nb x nb snapshot matrix: (A A^H)
    ev = ev[::-1]; V = V[:, ::-1]; sp[:, j] = ev.clip(0); modes[j] = (A.T @ V[:, 0]) / np.linalg.norm(A.T @ V[:, 0])
for p, ph in zip(P, phi):
    j = np.argmin(np.abs(fr-p['w'])); m = modes[j]; ov = np.abs(np.vdot(ph.conj(), m))
    print('packet w=%.1f: SPOD bin w=%.3f  lam1/lam2=%.1f  overlap |<phi,psi>|=%.3f  rank-1 fraction of energy at that bin=%.3f' % (p['w'], fr[j], sp[0, j]/sp[1, j], ov, sp[0, j]/sp[:, j].sum()))
# DMD on rank-r POD basis
r = 6; Ur = U[:, :r]; Xr = Ur.T @ Xf; A = Xr[:, 1:] @ np.linalg.pinv(Xr[:, :-1]); mu = np.linalg.eigvals(A); om = np.log(mu)/dt
print('DMD (r=6): omega=', np.round(sorted(om, key=lambda z: -z.imag), 3))
fig, ax = plt.subplots(1, 3, figsize=(10.8, 3.4))
ax[0].semilogy(np.arange(1, 11), lam[:10]/lam.sum(), 'ko', label='POD'); ax[0].set_ylim(1e-4, 1); ax[0].set_xlabel('mode number'); ax[0].set_ylabel('energy fraction')
for q, (c, ls) in enumerate(zip('krb', fs.LS)): ax[1].semilogy(fr[1:], sp[q, 1:], c, ls=ls, label='SPOD mode %d' % (q+1))
ax[1].set_xlim(0, 6); ax[1].set_xlabel(r'$\omega$ (rad/s)'); ax[1].set_ylabel(r'$\lambda_q(\omega)$'); ax[1].legend(loc='upper right', fontsize=8)
j = np.argmin(np.abs(fr-2.0)); m = modes[j]; ph = phi[0].conj(); m = m*np.exp(-1j*np.angle(np.vdot(ph, m)))
ax[2].plot(x, np.real(m), 'k', label='SPOD mode (re)'); ax[2].plot(x, np.real(ph), 'r--', label='true shape (re)'); ax[2].plot(x, np.abs(m), 'b:', label='|SPOD mode|')
ax[2].set_xlabel(r'$x$'); ax[2].set_ylabel('mode amplitude'); ax[2].legend(loc='upper right', fontsize=7)
fig.tight_layout(); fs.save(fig, 'ch32_more4_spod', source_data=['synthetic stochastic wave packets, seed 7'], params=dict(nx=nx, nt=nt, dt=dt, Nfft=Nf, packets=P))
