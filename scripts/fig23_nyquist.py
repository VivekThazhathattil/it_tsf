"""Aliasing: sinusoid sampled below Nyquist, and a turbulence-like spectrum sampled with and without anti-alias filter."""
from fig23_common import *
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
f0, fsamp = 7.0, 10.0; t = np.linspace(0, 1, 2000); ts = np.arange(0, 1, 1/fsamp)
ax[0].plot(t, np.sin(2*np.pi*f0*t), 'k-', label='7 kHz tone'); ax[0].plot(t, np.sin(2*np.pi*(f0-fsamp)*t), 'r--', label='3 kHz alias'); ax[0].plot(ts, np.sin(2*np.pi*f0*ts), 'bo', ms=4, label='samples at 10 kS/s')
ax[0].set_xlabel('time (ms)'); ax[0].set_ylabel('signal'); ax[0].legend(fontsize=7, loc='lower left')
U = 10.0; eta = 0.24e-3; feta = U/(2*np.pi*eta); print('f_eta kHz', feta/1e3, 'kmax*eta=1 ->', U/(2*np.pi*eta))
f = np.logspace(0, 5, 2000); S = f**(-5/3)*np.exp(-5.2*2*np.pi*f/U*eta)       # model frequency spectrum via Taylor, S ~ f^-5/3 exp(-beta k eta)
ax[1].loglog(f/1e3, S/S[0], 'k-', label='true spectrum')
for fsmp, c, ls in [(10e3, 'r', '--'), (40e3, 'b', '-.')]:
    fn = fsmp/2; fold = np.zeros_like(f); ff = np.linspace(0, 6e5, 600001); Sf = ff**(-5/3+0j)
    Sx = np.where(ff > 0, np.maximum(ff, 1e-9)**(-5/3)*np.exp(-5.2*2*np.pi*ff/U*eta), 0)
    # aliased PSD at f in [0, fn): sum over images |f +/- 2 m fn|
    for m in range(0, 30):
        for sgn in ([1] if m == 0 else [1, -1]):
            fi = np.abs(f+sgn*2*m*fn); fold += np.maximum(fi, 1e-9)**(-5/3)*np.exp(-5.2*2*np.pi*fi/U*eta)
    mask = f < fn; ax[1].loglog(f[mask]/1e3, fold[mask]/S[0], color=c, ls=ls, label='aliased, $f_s=%d$ kHz' % (fsmp/1e3))
    print(fsmp, 'S(fn) true', (fn**(-5/3)*np.exp(-5.2*2*np.pi*fn/U*eta)), 'aliased', fold[np.argmin(abs(f-fn*0.99))])
ax[1].set_xlabel('frequency (kHz)'); ax[1].set_ylabel('PSD (arb. units)'); ax[1].set_ylim(1e-12, 2); ax[1].legend(fontsize=7)
fs.save(fig, 'ch23_nyquist', params=dict(U=U, eta=eta))
