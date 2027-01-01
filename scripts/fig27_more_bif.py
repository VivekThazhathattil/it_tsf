"""Ch27 more: normal forms of the codimension-one bifurcations met in fluid mechanics."""
from figstyle import *
fig, ax = plt.subplots(2, 2, figsize=(6.8, 5.2))
def lab(a, s, xl=r'$\mu$', yl=r'state $a$'):
    a.set_xlabel(xl); a.set_ylabel(yl); a.text(0.04, 0.95, s, transform=a.transAxes, fontsize=8, va='top'); a.axhline(0, color='gray', lw=0.4)
mn = np.linspace(-1, 0, 100); mp = np.linspace(0, 1, 200)
a = ax[0, 0]; a.plot(mn, 0*mn, 'k-'); a.plot(mp, 0*mp, 'r--'); a.plot(mp, np.sqrt(mp), 'k-'); a.plot(mp, -np.sqrt(mp), 'k-'); lab(a, r'(a) supercritical pitchfork, $\dot a=\mu a-a^3$'); a.set_ylim(-1.3, 1.3)
a = ax[0, 1]; m2 = np.linspace(-0.25, 0, 200); m3 = np.linspace(0, 0.6, 200); s = lambda m, sg: np.sqrt((1+sg*np.sqrt(1+4*m))/2)
for sg in (1, -1):
    for q in (1, -1): a.plot(m2, q*s(m2, sg), 'k-' if sg == 1 else 'r--')
a.plot(m3, s(m3, 1), 'k-'); a.plot(m3, -s(m3, 1), 'k-'); a.plot(mn[mn > -0.6], 0*mn[mn > -0.6], 'k-'); a.plot(mp[mp < 0.6], 0*mp[mp < 0.6], 'r--')
a.set_xlim(-0.6, 0.6); a.set_ylim(-1.6, 1.6); lab(a, r'(b) subcritical pitchfork, $\dot a=\mu a+a^3-a^5$')
a.annotate('', (-0.25, 0.75), (0.0, 0.75), arrowprops=dict(arrowstyle='<->')); a.text(-0.5, 0.85, 'hysteresis', fontsize=7)
a = ax[1, 0]; mf = np.linspace(-1, 0, 200); a.plot(mf, -np.sqrt(-mf), 'k-'); a.plot(mf, np.sqrt(-mf), 'r--'); a.set_xlim(-1, 0.4); lab(a, r'(c) saddle-node, $\dot a=\mu+a^2$'); a.texts[0].set_position((0.04, 0.3)); a.texts[0].set_ha('left')
a.plot([0], [0], 'ko', ms=3)
a = ax[1, 1]; t = np.linspace(0, 40, 1000)
for m, ls, c in [(-0.1, ':', 'b'), (0.05, '--', 'r'), (0.2, '-', 'k')]:
    B = m*0.01*np.exp(2*m*t)/(m+0.01*(np.exp(2*m*t)-1)); a.plot(t, np.sqrt(B)*np.cos(t), ls, color=c, lw=0.9, label=f'$\\mu={m}$')
lab(a, r'(d) Hopf, $\dot A=(\mu+\mathrm{i}\omega)A-|A|^2A$', xl=r'time $t$', yl=r'$\mathrm{Re}\,A$'); a.legend(fontsize=6.5, loc='lower left'); a.set_ylim(-0.75, 0.75)
fig.tight_layout(); save(fig, 'ch27_more_bif', params=dict(omega=1.0, A0=0.1))
