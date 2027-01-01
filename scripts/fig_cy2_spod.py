"""POD of a travelling structure: plain POD (laboratory frame) versus POD after shifting into the co-moving frame."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
from figstyle import plt, LS
L, N, Nt, c = 40., 512, 400, 1.0; x = np.arange(N)*L/N - L/2; kx = 2*np.pi*np.fft.fftfreq(N, L/N)
t = np.linspace(0, 30, Nt, endpoint=False); rng = np.random.default_rng(3)
def shift(q, s):  # q(x) -> q(x - s), spectral, per snapshot
    return np.real(np.fft.ifft(np.fft.fft(q, axis=0)*np.exp(-1j*kx[:, None]*s[None, :]), axis=0))
f0 = np.exp(-x**2/2); f1 = x*np.exp(-x**2/2); f2 = (x**2-1)*np.exp(-x**2/2)*0.5
def frame(nmod, amp):
    a = np.zeros((3, Nt)); a[0] = 1
    for j in range(1, nmod): a[j] = amp*rng.standard_normal(Nt)  # independent temporal amplitudes of extra shapes
    return a[0][None]*f0[:, None] + a[1][None]*f1[:, None] + a[2][None]*f2[:, None]
cases = {'one rigid structure': frame(1, 0), 'plus 1 fluctuating shape': frame(2, 0.4), 'plus 2 fluctuating shapes': frame(3, 0.4)}
fig, ax = plt.subplots(1, 2, figsize=(8.8, 3.3)); fig.subplots_adjust(wspace=0.35)
for (lab, comoving), col, ls in zip(cases.items(), 'krb', LS):
    lab_frame = shift(comoving, c*t)  # transported at speed c
    s_lab = np.linalg.svd(lab_frame, compute_uv=False); s_co = np.linalg.svd(shift(lab_frame, -c*t), compute_uv=False)
    e_lab = s_lab**2/np.sum(s_lab**2); e_co = s_co**2/np.sum(s_co**2)
    n = 12; ax[0].semilogy(np.arange(1, n+1), e_lab[:n], col, ls=ls, marker='o', ms=3, label=lab); ax[1].semilogy(np.arange(1, n+1), np.maximum(e_co[:n], 1e-17), col, ls=ls, marker='o', ms=3, label=lab)
    print(lab, 'modes for 99.9% energy: lab', int(np.searchsorted(np.cumsum(e_lab), 0.999)+1), 'comoving', int(np.searchsorted(np.cumsum(e_co), 0.999)+1))
ax[0].set_xlabel('mode index'); ax[0].set_ylabel('energy fraction, lab frame'); ax[1].set_xlabel('mode index'); ax[1].set_ylabel('energy fraction, co-moving'); ax[0].legend(loc='lower left', fontsize=7); ax[0].set_ylim(1e-10, 2); ax[1].set_ylim(1e-10, 2)
fs.save(fig, 'ch32_cy_spod', params=dict(L=L, N=N, Nt=Nt, c=c))
