import numpy as np, figstyle as fs
plt = fs.plt
Hb = lambda q: -q*np.log2(q)-(1-q)*np.log2(1-q)
D = np.linspace(1e-6, 0.5, 400); S = 1-Hb(D)
fig, ax = plt.subplots()
ax.plot(np.r_[0, D], np.r_[1, S], 'r-', label=r'$S(D)=1-H_b(D)$ (fair coin)')
ax.plot([0, .5], [1, 0], 'k--', label=r'chord between $D=0$ and $D=\frac{1}{2}$')
ax.plot([.11], [1-Hb(.11)], 'ro'); ax.plot([.11], [1-.22], 'ks')
ax.annotate('curve: 0.50 bit', (.11, .5), (.24, .3), arrowprops=dict(arrowstyle='->', color='r'), color='r', fontsize=9)
ax.annotate('chord: 0.78 bit', (.11, .78), (.2, .85), arrowprops=dict(arrowstyle='->'), fontsize=9)
ax.set_xlabel(r'allowed distortion $D$ (fraction of wrong bits)'); ax.set_ylabel(r'$S(D)$ (bit per symbol)')
ax.set_xticks([0, .11, .25, .5]); ax.set_yticks([0, .5, 1]); ax.legend(loc='lower left')
fs.save(fig, 'ch07_audit_Sconvex', params=dict(p=0.5, D_marked=0.11))
