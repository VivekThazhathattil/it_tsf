import numpy as np, figstyle as fs
plt = fs.plt
Hb = lambda q: -q*np.log2(q)-(1-q)*np.log2(1-q)
D = np.linspace(1e-6, .5-1e-6, 500)
fig, ax = plt.subplots()
ax.plot(np.r_[0, D, .5], np.r_[1, 1-Hb(D), 0], 'b--', label=r'Hamming: $1-h_b(D)$')
S = Hb(.5-D)-.5*Hb(2*D)
ax.plot(np.r_[0, D, .5], np.r_[1, S, 0], 'r-', label=r'one-sided: $S(D)=h_b(\frac{1}{2}-D)-\frac{1}{2}h_b(2D)$')
ax.plot([.1, .1], [1-Hb(.1), Hb(.4)-.5*Hb(.2)], 'ko', ms=4)
ax.annotate('0.531', (.1, 1-Hb(.1)), (.16, .3), arrowprops=dict(arrowstyle='->'), fontsize=9)
ax.annotate('0.610', (.1, Hb(.4)-.5*Hb(.2)), (.02, .45), arrowprops=dict(arrowstyle='->'), fontsize=9)
ax.set_xlabel(r'allowed distortion $D$'); ax.set_ylabel('rate (bit per symbol)')
ax.set_xticks([0, .1, .25, .5]); ax.set_yticks([0, .5, 1]); ax.legend(loc='upper right')
fs.save(fig, 'ch07_audit_onesided', params=dict(p=0.5))
