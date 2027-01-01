"""Numerical dispersion: phase and group velocity of central schemes, wave-packet advection (ch15 more2)."""
from figstyle import *
kh = np.linspace(0, np.pi, 400)
kt = {2: np.sin(kh), 4: 4/3*np.sin(kh)-np.sin(2*kh)/6}
cp = {p: kt[p]/np.where(kh == 0, 1, kh) for p in kt}
cg = {2: np.cos(kh), 4: 4/3*np.cos(kh)-np.cos(2*kh)/3}
def advect(p, N=1200, T=300.0, k0=1.2, sig=40.0, dt=0.1):
    h = 1.0; x = np.arange(N)*h; x0 = 250.0
    u = np.exp(-((x-x0)/sig)**2)*np.cos(k0*(x-x0))
    def D(u):
        if p == 2: return (np.roll(u, -1)-np.roll(u, 1))/(2*h)
        return (8*(np.roll(u, -1)-np.roll(u, 1))-(np.roll(u, -2)-np.roll(u, 2)))/(12*h)
    for i in range(int(round(T/dt))):
        a = -D(u); b = -D(u+dt*a/2); c = -D(u+dt*b/2); d = -D(u+dt*c); u = u+dt*(a+2*b+2*c+d)/6
    return x, u, x0
fig, ax = plt.subplots(1, 3, figsize=(10.5, 3.0))
ax[0].plot(kh, np.ones_like(kh), 'k:', lw=0.8, label='exact')
for p, c, ls in [(2, 'r', '--'), (4, 'b', '-.')]:
    ax[0].plot(kh, cp[p], c, ls=ls, label=r'$c_p/c$, order %d' % p); ax[0].plot(kh, cg[p], c, ls=':', lw=1.0, label=r'$c_g/c$, order %d' % p)
ax[0].set_xlabel(r'$kh$'); ax[0].set_ylabel('speed / $c$'); ax[0].legend(fontsize=7, loc='lower left'); ax[0].set_ylim(-1.5, 1.2)
T = 300.0
for j, (p, c, ls) in enumerate([(2, 'r', '--'), (4, 'b', '-.')]):
    x, u, x0 = advect(p, T=T); k0 = 1.2
    cgp = np.interp(k0, kh, cg[p]); print('order', p, 'cg(kh=1.2)=', cgp, 'predicted centre', x0+cgp*T)
    ax[1].plot(x, u, c, ls=ls, label='order %d' % p)
xe = np.arange(1200.); ax[1].plot(xe, np.exp(-((xe-(250+T))/40)**2)*np.cos(1.2*(xe-(250+T))), 'k', lw=0.8, label='exact')
ax[1].set_xlim(200, 650); ax[1].set_xlabel('$x/h$'); ax[1].set_ylabel('$u$'); ax[1].legend(fontsize=7, loc='upper right', ncol=3); ax[1].set_ylim(-1.1, 1.6)
for p, c, ls in [(2, 'r', '--')]:
    x, u, x0 = advect(p, T=T, k0=2.2, sig=40.0)
    ax[2].plot(x, u, c, ls=ls, label='order 2, $kh=2.2$'); print('cg(2.2)=', np.cos(2.2), 'centre pred', x0+np.cos(2.2)*T)
x, u, x0 = advect(4, T=T, k0=2.2, sig=40.0); ax[2].plot(x, u, 'b', ls='-.', label='order 4, $kh=2.2$'); print('4th cg', 4/3*np.cos(2.2)-np.cos(4.4)/3)
ax[2].plot(xe, np.exp(-((xe-(250+T))/40)**2)*np.cos(2.2*(xe-(250+T))), 'k', lw=0.8, label='exact'); ax[2].set_xlim(0, 650); ax[2].set_xlabel('$x/h$'); ax[2].set_ylabel('$u$'); ax[2].legend(fontsize=7, loc='upper right', ncol=1); ax[2].set_ylim(-1.1, 1.9)
fig.tight_layout(); save(fig, 'ch15_more2_disp', params=dict(T=T))
