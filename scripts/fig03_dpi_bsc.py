from figstyle import *
def kl(p, q): p, q = np.asarray(p, float), np.asarray(q, float); m = p > 0; return np.sum(p[m]*np.log2(p[m]/q[m]))
PX, QX = np.array([.8, .2]), np.array([.3, .7])
def bsc(P, e): return np.array([P[0]*(1-e)+P[1]*e, P[0]*e+P[1]*(1-e)])
fig, ax = plt.subplots(1, 2, figsize=(6.6, 2.9))
x = np.arange(2); w = 0.2
for j, (v, lab, c, h) in enumerate([(PX, r'$P_X$', 'r', ''), (QX, r'$Q_X$', 'b', ''), (bsc(PX, .1), r'$P_Y$', 'r', '//'), (bsc(QX, .1), r'$Q_Y$', 'b', '//')]):
    ax[0].bar(x+(j-1.5)*w, v, w, facecolor='none' if h else c, edgecolor=c, hatch=h, label=lab)
ax[0].set_xticks(x); ax[0].set_xticklabels(['state 0', 'state 1']); ax[0].set_ylabel('probability'); ax[0].legend(ncol=2, loc='upper center'); ax[0].set_ylim(0, 1.05)
e = np.linspace(0, .5, 201)
ax[1].plot(e, [kl(bsc(PX, a), bsc(QX, a)) for a in e], 'k-')
ax[1].plot(0.1, kl(bsc(PX, .1), bsc(QX, .1)), 'ro'); ax[1].axhline(kl(PX, QX), color='b', ls='--')
ax[1].text(0.02, kl(PX, QX)+0.02, r'$D(P_X\|Q_X)=0.771$', color='b', fontsize=8)
ax[1].set_xlabel(r'crossover probability $p$ of the channel'); ax[1].set_ylabel(r'$D(P_Y\|Q_Y)$ (bits)'); ax[1].set_ylim(0, 0.9)
fig.tight_layout(); print(kl(PX, QX), kl(bsc(PX, .1), bsc(QX, .1)))
save(fig, 'ch03_dpi_bsc', params=dict(crossover=0.1))
