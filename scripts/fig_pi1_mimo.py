"""PI1#8: 2x2 MIMO channel H=[[1,.9],[.9,1]] with unit noise per receive antenna: eigenmode water-filling vs equal power vs SISO."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
H = np.array([[1, .9], [.9, 1.]]); sv = np.linalg.svd(H, compute_uv=False); g = sv**2; N = 1 / g
print('singular values', sv, 'gains', g, 'noise levels 1/g', N, 'threshold P for mode 2', N[1] - N[0], 'cond', sv[0] / sv[1])
def wf(P):
    p = np.zeros(2); nu = P + N[0]
    if nu > N[1]: nu = (P + N.sum()) / 2; p = nu - N
    else: p[0] = P
    return p
dB = np.linspace(0, 40, 401); P = 10**(dB / 10)
Cw = np.array([np.sum(np.log2(1 + wf(x) * g)) for x in P]); Ce = np.array([np.sum(np.log2(1 + x / 2 * g)) for x in P])
Cs = np.log2(1 + P); Cdet = np.array([np.log2(np.linalg.det(np.eye(2) + x / 2 * H @ H.T)) for x in P])
print('check det formula', np.max(np.abs(Cdet - Ce)))
fr = np.array([wf(x)[1] / x for x in P])
for d in (10, 30):
    x = 10**(d / 10); i = int(d * 10); print(d, 'dB: WF %.3f equal %.3f SISO %.3f' % (Cw[i], Ce[i], Cs[i]), 'p=', wf(x), 'mode1 only', np.log2(1 + x * g[0]))
print('mode2 on at dB', 10 * np.log10(N[1] - N[0]))
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
ax[0].plot(dB, Cw, 'k-', label='water-filling (CSIT)'); ax[0].plot(dB, Ce, 'r--', label='equal power ($P/2$ each)'); ax[0].plot(dB, Cs, 'b-.', label=r'$1\times1$, unit gain')
ax[0].set_xlabel(r'total SNR $P/\sigma^2$ (dB)'); ax[0].set_ylabel('capacity (bit/use)'); ax[0].legend(loc='upper left', fontsize=8)
ax[1].plot(dB, fr, 'k-', label='water-filling'); ax[1].plot(dB, 0.5 * np.ones_like(dB), 'r--', label='equal power')
ax[1].axvline(10 * np.log10(N[1] - N[0]), color='b', ls=':', lw=1); ax[1].set_xlabel(r'total SNR $P/\sigma^2$ (dB)'); ax[1].set_ylabel('power fraction, weak mode'); ax[1].legend(loc='center left', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch19_pi_mimo', params=dict(H=H.tolist()))
