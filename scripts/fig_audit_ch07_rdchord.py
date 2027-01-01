import numpy as np, figstyle as fs
plt = fs.plt
Hb = lambda q: -q*np.log2(q)-(1-q)*np.log2(1-q)
p = .3; R = lambda D: Hb(p)-Hb(D)
D = np.linspace(1e-6, p, 400)
fig, ax = plt.subplots()
ax.plot(np.r_[0, D, .5], np.r_[Hb(p), R(D), 0], 'r-', label=r'$R(D)=h_b(0.3)-h_b(D)$')
D1, D2 = .05, .25
ax.plot([D1, D2], [R(D1), R(D2)], 'k--', label='time sharing (chord)')
ax.plot([D1, D2], [R(D1), R(D2)], 'ko', ms=5)
Dm = (D1+D2)/2
ax.plot([Dm], [R(Dm)], 'rs'); ax.plot([Dm], [(R(D1)+R(D2))/2], 'ks')
ax.annotate('curve: 0.272 bit', (Dm, R(Dm)), (.27, .25), arrowprops=dict(arrowstyle='->', color='r'), color='r', fontsize=9)
ax.annotate('chord: 0.333 bit', (Dm, (R(D1)+R(D2))/2), (.22, .5), arrowprops=dict(arrowstyle='->'), fontsize=9)
ax.set_xlabel(r'allowed distortion $D$ (fraction of wrong bits)'); ax.set_ylabel(r'$R(D)$ (bit per symbol)')
ax.set_xticks([0, .05, .15, .25, .3]); ax.set_yticks([0, .3, .6, .8813]); ax.set_yticklabels(['0', '0.3', '0.6', '0.881']); ax.legend(loc='upper right')
ax.set_xlim(0, .32)
fs.save(fig, 'ch07_audit_rdchord', params=dict(p=p, D1=D1, D2=D2))
