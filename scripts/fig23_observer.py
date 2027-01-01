"""Lorenz-63 nudging observer: which single variable makes the full state observable?"""
from fig23_common import *
sg, rho, bt = 10.0, 28.0, 8/3
def f(s): return np.array([sg*(s[1]-s[0]), s[0]*(rho-s[2])-s[1], s[0]*s[1]-bt*s[2]])
dt = 0.002; K = 30.0
def run(comp, T=20.0, seed=0):
    rg = np.random.default_rng(seed); s = np.array([1., 1, 1])
    for i in range(5000):
        k1 = f(s); k2 = f(s+dt/2*k1); k3 = f(s+dt/2*k2); k4 = f(s+dt*k3); s = s+dt/6*(k1+2*k2+2*k3+k4)
    o = s+np.array([5., -4, 6]); n = int(T/dt); err = np.empty(n); Hc = np.zeros(3); Hc[comp] = 1
    for i in range(n):
        g = lambda st_s, st_o: (f(st_s), f(st_o)+K*Hc*(st_s-st_o))
        a1, b1 = g(s, o); a2, b2 = g(s+dt/2*a1, o+dt/2*b1); a3, b3 = g(s+dt/2*a2, o+dt/2*b2); a4, b4 = g(s+dt*a3, o+dt*b3)
        s = s+dt/6*(a1+2*a2+2*a3+a4); o = o+dt/6*(b1+2*b2+2*b3+b4); err[i] = np.linalg.norm(s-o)
    return np.arange(n)*dt, err
fig, ax = plt.subplots(figsize=(4.8, 3.1))
for comp, nm, c, ls in [(0, '$x$', 'k', '-'), (1, '$y$', 'b', '--'), (2, '$z$', 'r', '-.')]:
    t, e = run(comp); ax.semilogy(t, e, color=c, ls=ls, label='observe '+nm); print(nm, 'final err', e[-1], 'mean last 5', e[-2500:].mean())
ax.set_xlabel('time $t$'); ax.set_ylabel(r'state error $\|s-\tilde s\|$'); ax.legend(fontsize=8); ax.set_ylim(1e-12, 1e2)
fs.save(fig, 'ch23_observer', params=dict(K=K, dt=dt))
