"""ch15 more4: 3-point first derivative on non-uniform grids: naive (f+ - f-)/(h+ + h-) vs Lagrange weights; smooth vs jittered grids."""
from figstyle import *
f = lambda x: np.sin(2*np.pi*x); fp = lambda x: 2*np.pi*np.cos(2*np.pi*x)
def grids(M, kind, seed=1):
    xi = np.linspace(0, 1, M+1)
    if kind == 'smooth': return xi+0.16*np.sin(2*np.pi*xi)/(2*np.pi)
    rng = np.random.default_rng(seed); x = xi.copy(); x[1:-1] += (rng.random(M-1)-0.5)*0.6/M; return x
def ders(x):
    hm = x[1:-1]-x[:-2]; hp = x[2:]-x[1:-1]; fm, f0, fpl = f(x[:-2]), f(x[1:-1]), f(x[2:])
    naive = (fpl-fm)/(hp+hm); lag = -hp/(hm*(hm+hp))*fm+(hp-hm)/(hm*hp)*f0+hm/(hp*(hm+hp))*fpl
    return naive, lag, fp(x[1:-1]), hp/hm
Ms = [20, 40, 80, 160, 320, 640]; out = {}
for kind in ('smooth', 'jitter'):
    E = []
    for M in Ms:
        x = grids(M, kind); n, l, ex, rr = ders(x); E.append((np.abs(n-ex).max(), np.abs(l-ex).max(), rr.min(), rr.max()))
    out[kind] = np.array(E)
    e = out[kind]; print(kind, 'naive errors', ['%.2e' % v for v in e[:, 0]], 'orders', np.round(np.log2(e[:-1, 0]/e[1:, 0]), 2)); print(kind, 'Lagrange errors', ['%.2e' % v for v in e[:, 1]], 'orders', np.round(np.log2(e[:-1, 1]/e[1:, 1]), 2)); print(' ratio range at M=80', e[2, 2], e[2, 3])
fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.3)); H = 1/np.array(Ms)
for a, kind, ttl in ((ax[0], 'smooth', 'smoothly stretched'), (ax[1], 'jitter', 'jittered')):
    a.loglog(H, out[kind][:, 0], 'ro--', ms=4, label='naive central quotient'); a.loglog(H, out[kind][:, 1], 'ks-', ms=4, label='3-point Lagrange'); a.loglog(H, 5e2*H**2, 'b:', lw=0.9, label='slope 2'); a.loglog(H, 30*H, 'g-.', lw=0.9, label='slope 1')
    a.set_xlabel('mean spacing $1/M$'); a.set_ylabel('max error of $f\'$'); a.legend(loc='lower right', fontsize=8); a.set_title('') 
ax[0].text(0.03, 0.9, 'smoothly stretched grid', transform=ax[0].transAxes, fontsize=8); ax[1].text(0.03, 0.9, 'randomly jittered grid', transform=ax[1].transAxes, fontsize=8)
fig.tight_layout(); save(fig, 'ch15_more4_stretch', params=dict(Ms=Ms))
