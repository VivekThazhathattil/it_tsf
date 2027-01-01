"""Ch28 more: Rossby number Ro=U/(fL) in the (L,U) plane for f at 45N and 20N, with order-of-magnitude phenomena."""
from figstyle import *
Om = 7.292e-5; f45 = 2*Om*np.sin(np.radians(45)); f = f45
L = np.logspace(-1, 7, 100)
fig, ax = plt.subplots(figsize=(5.6, 3.8))
for Ro, ls, c in [(0.01, ':', 'c'), (0.1, '-.', 'b'), (1, '-', 'k'), (10, '--', 'r'), (100, ':', 'm')]:
    ax.loglog(L, Ro*f*L, ls, color=c, label=fr'$Ro={Ro}$')
pts = [('synoptic\ncyclone', 1e6, 10, 1.3, 0.3), ('ocean mesoscale eddy', 5e4, 0.3, 1.5, 0.4), ('Gulf Stream', 5e4, 1.0, 0.15, 1.6), ('hurricane (outer)', 3e5, 30, 0.012, 1.0), ('tornado', 1e2, 80, 1.6, 0.7), ('bathtub vortex', 0.2, 0.2, 1.6, 0.5)]
for n, l, u, dx, dy in pts:
    ax.plot(l, u, 'ko', ms=3); ax.annotate(n, (l, u), (l*dx, u*dy), fontsize=6.5)
ax.set_xlim(0.03, 3e7); ax.set_ylim(3e-3, 300); ax.set_xlabel(r'length scale $L$ (m)'); ax.set_ylabel(r'velocity scale $U$ (m/s)'); ax.legend(fontsize=7, loc='upper left')
fig.tight_layout(); save(fig, 'ch28_more_rossby', params=dict(f=f45))
print(f45, [(n, u/(f45*l)) for n, l, u, dx, dy in pts])
