"""Maximum entropy: Jaynes dice with prescribed mean, and entropy of a 4-level system vs temperature."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
from scipy.optimize import brentq
plt = fs.plt
faces = np.arange(1, 7)
def dice(m):
    f = lambda lam: (faces*np.exp(-lam*faces)).sum()/np.exp(-lam*faces).sum() - m
    lam = brentq(f, -5, 5) if abs(m-3.5) > 1e-9 else 0.0
    p = np.exp(-lam*faces); return p/p.sum(), lam
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
w = 0.2
for i, (m, c) in enumerate(zip([2.5, 3.5, 4.5, 5.5], 'kbrg')):
    p, lam = dice(m); H = -(p*np.log2(p)).sum()
    ax[0].bar(faces+(i-1.5)*w, p, w, color=c, alpha=0.8, label=r'$\bar n=%.1f$, $H=%.3f$ bit' % (m, H))
    print('mean', m, 'lambda', round(lam, 4), 'p', np.round(p, 4), 'H', round(H, 4))
ax[0].set_xlabel('face $n$'); ax[0].set_ylabel('probability $p_n$'); ax[0].legend(loc='upper center', fontsize=7)
E = np.array([0., 1, 2, 3]); T = np.logspace(-1.5, 1.5, 200)
S = []; U = []
for t in T:
    p = np.exp(-E/t); p /= p.sum(); S.append(-(p*np.log(p)).sum()); U.append((p*E).sum())
ax[1].semilogx(T, S, 'k-', label=r'$S/k_B$'); ax[1].axhline(np.log(4), color='r', ls='--', label=r'$\ln 4$')
ax[1].set_xlabel(r'$k_BT/\Delta E$'); ax[1].set_ylabel(r'$S/k_B$ (nat)'); a2 = ax[1].twinx(); a2.semilogx(T, U, 'b:', label=r'$\langle E\rangle/\Delta E$')
a2.set_ylabel(r'$\langle E\rangle/\Delta E$', color='b'); ax[1].legend(loc='center left', fontsize=8)
fs.save(fig, 'ch23_maxent', params=dict(means=[2.5, 3.5, 4.5, 5.5]))
