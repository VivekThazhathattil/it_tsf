"""Permutation entropy of the logistic map vs r, and of Lorenz / noise signals."""
from fig23_common import *
from math import factorial
from itertools import permutations
def pe(x, d=5, tau=1):
    n = len(x)-(d-1)*tau; M = np.stack([x[i*tau:i*tau+n] for i in range(d)], 1)
    rk = np.argsort(M, axis=1); code = np.zeros(n, np.int64)
    for j in range(d): code = code*d + rk[:, j]
    _, c = np.unique(code, return_counts=True); p = c/n
    return -(p*np.log(p)).sum()/np.log(factorial(d))
rs = np.linspace(3.5, 4.0, 500); PE = []; LY = []
for r in rs:
    x = 0.3; 
    for i in range(500): x = r*x*(1-x)
    s = np.empty(20000); l = 0
    for i in range(20000): x = r*x*(1-x); s[i] = x; l += np.log(abs(r*(1-2*x))+1e-300)
    PE.append(pe(s, 5)); LY.append(l/20000)
fig, ax = plt.subplots(2, 1, figsize=(5.2, 4.4), sharex=True)
ax[0].plot(rs, PE, 'k-', lw=0.7); ax[0].set_ylabel('normalised PE ($d=5$)'); ax[0].set_ylim(0, 1)
ax[1].plot(rs, LY, 'r-', lw=0.7); ax[1].axhline(0, color='k', ls=':'); ax[1].set_xlabel('$r$'); ax[1].set_ylabel(r'$\lambda$ (nat/iteration)')
fs.save(fig, 'ch23_perm_entropy', params=dict(d=5, N=20000))
print('PE r=4', pe(np.array([0.3]*1) if False else None) if False else '')
# numbers for text: noise, Lorenz x at several sampling steps, sine, tiny pattern example
rng = np.random.default_rng(0); print('white noise', pe(rng.normal(size=200000), 5), pe(rng.normal(size=200000), 3))
sg, rho, bt = 10.0, 28.0, 8/3
def f(s): return np.array([sg*(s[1]-s[0]), s[0]*(rho-s[2])-s[1], s[0]*s[1]-bt*s[2]])
def rk4(s, dt): k1 = f(s); k2 = f(s+dt/2*k1); k3 = f(s+dt/2*k2); k4 = f(s+dt*k3); return s+dt/6*(k1+2*k2+2*k3+k4)
s = np.array([1., 1, 1]); X = []
for i in range(2000): s = rk4(s, 0.01)
for i in range(100000): s = rk4(s, 0.01); X.append(s[0])
X = np.array(X)
for k in [1, 5, 20, 100]: print('Lorenz x, sampling step', 0.01*k, 'PE5', round(pe(X[::k], 5), 3), 'PE3', round(pe(X[::k], 3), 3))
print('sine', pe(np.sin(0.1*np.arange(20000)), 5))
print('pattern counts d=3 for example', [pe(np.array(v), 3) for v in ([4, 7, 9, 10, 6, 11, 3],)])
