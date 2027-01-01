import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
m = np.linspace(-2, 2, 200)
fig, ax = plt.subplots(figsize=(5.6, 3.6))
ax.axvspan(-2, -1, color='0.9'); ax.axvspan(-1, 0, color='0.8'); ax.axvspan(0, 1, color='0.9'); ax.axvspan(1, 2, color='0.8')
ax.plot(m, m-1, 'k-', label=r'$u_n-c$'); ax.plot(m, m, 'r--', label=r'$u_n$ (three waves)'); ax.plot(m, m+1, 'b-.', label=r'$u_n+c$')
ax.axhline(0, color='g', ls=':', lw=1.2)
for x0, t in [(-1.5, '5 in\nsupersonic\ninlet'), (-0.5, '4 in\nsubsonic\ninlet'), (0.5, '1 in\nsubsonic\noutlet'), (1.5, '0 in\nsupersonic\noutlet')]:
    ax.text(x0, -2.8, t, ha='center', va='bottom', fontsize=7.5)
ax.set_xlim(-2, 2); ax.set_ylim(-3, 3); ax.set_xticks([-2, -1, 0, 1, 2]); ax.set_yticks([-3, -2, -1, 0, 1, 2, 3])
ax.set_xlabel(r'$u_n/c$ (outward normal velocity over sound speed)'); ax.set_ylabel(r'wave speed $\lambda/c$')
ax.text(1.95, -0.5, 'below the dotted line:\nwave enters the domain', ha='right', va='top', fontsize=7.5)
ax.legend(fontsize=8, loc='upper left')
fs.save(fig, 'ch15_audit_nscbc', params=dict(note='eigenvalues u_n-c, u_n, u_n+c of the normal flux Jacobian, scaled by c'))
