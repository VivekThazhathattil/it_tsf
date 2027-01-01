"""wk3 item 33: Hilbert transform, analytic signal, envelope and instantaneous frequency of a modulated shedding-type signal; Bedrosian condition."""
import numpy as np, figstyle as fs, matplotlib.pyplot as plt
from scipy.signal import hilbert
fsamp = 200.; t = np.arange(0, 20, 1/fsamp); f0 = 10.
def test(fm, depth=0.5, df=1.0):
    A = 1 + depth*np.cos(2*np.pi*fm*t); ph = 2*np.pi*f0*t + (df/fm)*np.sin(2*np.pi*fm*t)  # FM with peak deviation df (Hz)
    s = A*np.cos(ph); z = hilbert(s); Ah = np.abs(z); fi = np.gradient(np.unwrap(np.angle(z)), t)/(2*np.pi); fe = f0 + df*np.cos(2*np.pi*fm*t)
    m = (t > 1) & (t < t[-1] - 1)
    return A, s, Ah, fi, fe, m
fig, ax = plt.subplots(1, 3, figsize=(7.6, 3.0)); out = {}
for fm in (0.5, 3.0, 12.0):
    A, s, Ah, fi, fe, m = test(fm); out[fm] = (np.sqrt(np.mean((Ah - A)[m]**2)), np.sqrt(np.mean((fi - fe)[m]**2)))
A, s, Ah, fi, fe, m = test(0.5); sel = (t > 4) & (t < 6)
ax[0].plot(t[sel], s[sel], 'k-', lw=0.8); ax[0].plot(t[sel], Ah[sel], 'r--', label='$|z|$'); ax[0].plot(t[sel], A[sel], 'b:', label='true $A$'); ax[0].set_ylabel(r'$s(t)$'); ax[0].set_ylim(-1.7, 2.2); ax[0].legend(fontsize=7, loc='upper center', ncol=2)
A, s, Ah, fi, fe, m = test(12.0); sel = (t > 4) & (t < 5)
ax[1].plot(t[sel], A[sel], 'b:', label='true envelope $A$'); ax[1].plot(t[sel], Ah[sel], 'r--', label='$|z|$'); ax[1].set_ylabel('envelope'); ax[1].set_ylim(0.2, 2.0); ax[1].legend(fontsize=7, loc='upper center', ncol=2)
ax[2].plot(t[sel], fe[sel], 'b:', label='true'); ax[2].plot(t[sel], fi[sel], 'r--', label='from phase of $z$'); ax[2].set_ylabel('instantaneous frequency (Hz)'); ax[2].set_ylim(3, 17); ax[2].legend(fontsize=7, loc='upper center', ncol=2)
for a in ax: a.set_xlabel('$t$ (s)')
fig.tight_layout(); fs.save(fig, 'ch32_wk_hilbert', params=dict(fs=fsamp, f0=f0))
for fm, (ea, ef) in out.items(): print('fm', fm, 'rms envelope error', round(ea, 4), 'rms inst-freq error (Hz)', round(ef, 4))
# check H = -i sgn(w): hilbert of cos is sin
x = np.cos(2*np.pi*f0*t); print('max |Im z - sin|', np.max(np.abs(hilbert(x).imag - np.sin(2*np.pi*f0*t))[(t > 0.5) & (t < 19.5)]))
