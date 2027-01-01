"""Sub-pixel peak estimators for 1-D synthetic PIV windows: three-point Gaussian vs parabolic vs centroid; bias vs fractional displacement and particle-image diameter."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs, matplotlib.pyplot as plt
from scipy.special import erf
W, Np = 32, 8
def image(xp, d):
    # pixel-integrated Gaussian particle images, sigma = d/4 (1/e^2 diameter d), unit fill factor
    s = d/4; i = np.arange(W)
    return sum(0.5*(erf((i+1-p)/(np.sqrt(2)*s))-erf((i-p)/(np.sqrt(2)*s))) for p in xp)
def est(R, k):
    a, b, c = R[k-1], R[k], R[k+1]
    g = (np.log(a)-np.log(c))/(2*(np.log(a)+np.log(c)-2*np.log(b))) if min(a, b, c) > 0 else np.nan
    p = (a-c)/(2*(a-2*b+c)); cen = (c-a)/(a+b+c)
    return g, p, cen
rng = np.random.default_rng(4); fr = np.linspace(0, 0.9, 10); out = {}
for d in [1.0, 2.0, 3.0]:
    B = np.zeros((3, fr.size)); Sd = np.zeros((3, fr.size))
    for j, f in enumerate(fr):
        e = [[], [], []]
        for _ in range(400):
            xp = rng.uniform(4, W-4-4, Np); I1 = image(xp, d); I2 = image(xp+3+f, d)
            R = np.real(np.fft.ifft(np.conj(np.fft.fft(I1-I1.mean()))*np.fft.fft(I2-I2.mean())))   # circular, adequate here
            k = np.argmax(R[:8]); r = est(R, k)
            for q in range(3): e[q].append(r[q]+k-(3+f))
        for q in range(3): B[q, j] = np.nanmean(e[q]); Sd[q, j] = np.nanstd(e[q])
    out[d] = (B, Sd); print('d=%.1f px  max|bias| gauss=%.3f parab=%.3f centroid=%.3f ; rms-ish sd gauss=%.3f parab=%.3f' % (d, *np.abs(B).max(1), Sd[0].mean(), Sd[1].mean()))
fig, ax = plt.subplots(1, 3, figsize=(10.5, 3.4), sharey=True)
for a, d in zip(ax, [1.0, 2.0, 3.0]):
    B = out[d][0]
    for q, (c, ls, n) in enumerate(zip('krb', fs.LS, ['3-pt Gaussian', 'parabola', 'centroid'])): a.plot(fr, B[q], c, ls=ls, marker='o', ms=3, label=n)
    a.set_xlabel('fractional displacement (px)'); a.text(0.6, 0.06, r'$d_\tau=%g$ px' % d, transform=a.transAxes)
ax[0].set_ylabel('mean error (px)'); ax[0].legend(loc='upper left', fontsize=8); ax[0].set_ylim(-0.3, 0.3)
fig.tight_layout(); fs.save(fig, 'ch32_more4_subpix', source_data=['synthetic 1-D PIV windows, seed 4'], params=dict(W=W, Np=Np, trials=400))
