import numpy as np, figstyle as fs
from scipy.integrate import trapezoid
plt = fs.plt
x = np.linspace(-12, 12, 480001)
def g(x, m, s): return np.exp(-(x-m)**2/(2*s*s))/np.sqrt(2*np.pi*s*s)
def h(f): f = np.maximum(f, 1e-300); return -trapezoid(f*np.log2(f), x)
def mix(a, s): return 0.5*g(x, -a, s)+0.5*g(x, a, s)
s = 0.1; A = np.linspace(0, 4, 81)
H = np.array([h(mix(a, s)) for a in A]); V = A**2 + s**2; Hmax = 0.5*np.log2(2*np.pi*np.e*V)
fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 3.1))
a1.plot(x, g(x, 0, 1), 'k-', label=r'$N(0,1)$'); a1.plot(x, mix(3, s), 'r--', label=r'two spikes at $\pm3$')
a1.set_xlim(-5, 5); a1.set_xlabel('$x$'); a1.set_ylabel('density $f(x)$'); a1.legend(loc='upper left', fontsize=8)
a2.plot(A, H, 'r--', label='mixture $h(X)$'); a2.plot(A, Hmax, 'k-', label=r'Gaussian bound $\frac{1}{2}\log_2(2\pi e\,\mathrm{Var})$')
a2.axhline(0.5*np.log2(2*np.pi*np.e), color='b', ls=':', label=r'$h$ of $N(0,1)$')
a2.set_xlabel('half-separation $a$ of the spikes'); a2.set_ylabel('bit'); a2.legend(loc='upper left', fontsize=8)
fig.tight_layout(); fs.save(fig, 'ch06_more4_varent', params=dict(s=s))
print('hN01', 0.5*np.log2(2*np.pi*np.e), 'h narrow', 0.5*np.log2(2*np.pi*np.e*s*s), 'h mix a=3', h(mix(3, s)), 'var', 9+s*s, 'bound', 0.5*np.log2(2*np.pi*np.e*(9+s*s)))
for a in [0, 0.5, 1, 2, 3]: print(a, h(mix(a, s)))
