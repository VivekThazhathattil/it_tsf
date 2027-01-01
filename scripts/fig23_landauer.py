"""Brownian erasure of one bit in a double well V=B(t)(x^2-1)^2 + f(t) x, kT=gamma=1 (Sekimoto stochastic work)."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
plt = fs.plt
rng = np.random.default_rng(2)
B0, B1, F = 15.0, 1.0, 3.0
def prot(s):  # s in [0,1] -> B, f ; four stages: lower barrier, tilt on, raise barrier, tilt off
    sm = lambda a: 0.5-0.5*np.cos(np.pi*np.clip(a, 0, 1))
    B = B0 + (B1-B0)*sm(4*s) + (B0-B1)*sm(4*s-2)
    f = F*sm(4*s-1) - F*sm(4*s-3)
    return B, f
def run(tau, N=4000, dt=0.004):
    n = int(tau/dt); x = rng.choice([-1., 1.], N) + rng.normal(0, 0.25, N)  # equilibrium-ish in each well
    W = np.zeros(N); Bp, fp = prot(0)
    for i in range(1, n+1):
        B, f = prot(i/n)
        W += (B-Bp)*(x**2-1)**2 + (f-fp)*x      # dW = (dV/dt) dt at fixed x
        Bp, fp = B, f
        x += -(4*B*x*(x**2-1) + f)*dt + np.sqrt(2*dt)*rng.normal(size=N)
    return W, x
taus = [2, 5, 10, 20, 50, 100, 200, 400]; Wm = []; pl = []
for t in taus:
    W, x = run(t); p = (x < 0).mean(); Wm.append(W.mean()); pl.append(p)
    print(t, W.mean(), p, W.mean()-np.log(2), flush=True)
fig, ax = plt.subplots(1, 2, figsize=(7.4, 3.0))
Bs = np.array([prot(s) for s in np.linspace(0, 1, 400)])
ax[0].plot(np.linspace(0, 1, 400), Bs[:, 0], 'k-', label=r'barrier $B(t)/k_BT$'); ax[0].plot(np.linspace(0, 1, 400), Bs[:, 1], 'r--', label=r'tilt $f(t)/k_BT$')
ax[0].set_xlabel('$t/\\tau$'); ax[0].set_ylabel('protocol'); ax[0].legend(fontsize=8)
ax[1].loglog(taus, np.array(Wm), 'ko-', label=r'simulated mean work $\langle W\rangle$')
ax[1].axhline(np.log(2), color='r', ls='--', label=r'Landauer bound $k_BT\ln2$')
ax[1].set_xlabel(r'protocol duration $\tau$'); ax[1].set_ylabel(r'$\langle W\rangle/k_BT$'); ax[1].legend(fontsize=8)
fs.save(fig, 'ch23_landauer', params=dict(taus=taus, B0=B0, B1=B1, F=F, success=pl, Wm=Wm))
