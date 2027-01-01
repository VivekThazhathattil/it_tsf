"""Figures for the PP1 batch (information-theory practice problems). Run: python scripts/fig_pp1_all.py"""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs
import matplotlib.pyplot as plt
from scipy import special, stats, optimize
L2 = np.log(2)
h = lambda p: -(p*np.log2(p)+(1-p)*np.log2(1-p))
# 1. impulse vs spread power (ch06)
n = np.logspace(0, 3, 60)
fig, ax = plt.subplots()
for (snr, c), ls in zip([(1, 'k'), (3, 'r')], ['-', '--']):
    ax.loglog(n, np.log2(1+n*snr)/(2*n), c+ls, label=f'all power in slot 1, $P/N={snr}$')
    ax.loglog(n, 0.5*np.log2(1+snr)*np.ones_like(n), c+':', label=f'power spread evenly, $P/N={snr}$')
ax.set_xlabel('number of channel uses $n$'); ax.set_ylabel('rate per use (bit)'); ax.legend(loc='lower left')
fs.save(fig, 'ch06_pp_impulse', params=dict(snr=[1, 3]))
# 2. MI concave in p(x), convex in channel (ch04)
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.1))
pi = np.linspace(0.001, 0.999, 400); d = 0.11
I = lambda pi, d: h(pi*(1-d)+(1-pi)*d)-h(d)
ax[0].plot(pi, I(pi, d), 'k-', label='$I(X;Y)$, BSC(0.11)')
ax[0].plot([0.2, 0.8], [I(.2, d)]*2, 'r--', label='chord (linear in $p(x)$)')
ax[0].plot([0.5], [I(.5, d)], 'ro')
ax[0].set_xlabel('$p(x{=}1)$'); ax[0].set_ylabel('$I(X;Y)$ (bit)'); ax[0].legend(loc='lower center')
e = np.linspace(0.001, 0.999, 400)
ax[1].plot(e, I(0.5, e), 'k-', label='$I(X;Y)$, uniform input')
ax[1].plot([0.1, 0.9], [I(.5, .1)]*2, 'r--', label='chord (average of two channels)')
ax[1].plot([0.5], [0], 'ro'); ax[1].set_xlabel('crossover probability $\\delta$'); ax[1].set_ylabel('$I(X;Y)$ (bit)'); ax[1].legend(loc='upper center')
fig.tight_layout(); fs.save(fig, 'ch04_pp_miconv', params=dict(delta=d))
# 3. gamma max-entropy (ch06)
a1, a2 = 2.0, 0.5; r = a2-np.log(a1)
k = optimize.brentq(lambda k: special.digamma(k)-np.log(k)-r, 1e-4, 1e4); th = a1/k
s2 = 2*(np.log(a1)-a2)
x = np.linspace(0.01, 9, 600)
g = stats.gamma(k, scale=th); ln = stats.lognorm(np.sqrt(s2), scale=np.exp(a2)); ex = stats.expon(scale=a1)
fig, ax = plt.subplots()
ax.plot(x, g.pdf(x), 'k-', label=f'Gamma ($k={k:.2f}$), $h={g.entropy()/L2:.3f}$ bit')
ax.plot(x, ln.pdf(x), 'r--', label=f'log-normal, $h={ln.entropy()/L2:.3f}$ bit')
ax.set_ylim(0, 0.6); ax.set_xlabel('$x$'); ax.set_ylabel('probability density'); ax.legend()
fs.save(fig, 'ch06_pp_gamma', params=dict(alpha1=a1, alpha2=a2, k=k, theta=th))
print('gamma', k, th, g.entropy()/L2, ln.entropy()/L2, g.mean(), g.expect(np.log), ln.mean(), ln.expect(np.log))
# 4. coin flips: H(X) vs questions (ch01)
import heapq
def huff(p, N=120):
    pm = [p*(1-p)**(i) for i in range(N)]+[(1-p)**N]; hp = list(pm); heapq.heapify(hp); EL = 0
    while len(hp) > 1:
        a = heapq.heappop(hp); b = heapq.heappop(hp); EL += a+b; heapq.heappush(hp, a+b)
    return EL
ps = np.linspace(0.12, 0.9, 40)
fig, ax = plt.subplots()
ax.plot(ps, h(ps)/ps, 'k-', label='entropy $H(X)=h_b(p)/p$')
ax.plot(ps, 1/ps, 'r--', label='"is $X=1$? is $X=2$? ..." ($1/p$)')
ax.plot(ps, [huff(p) for p in ps], 'b-.', label='Huffman (best yes/no strategy)')
ax.set_xlabel('probability of heads $p$'); ax.set_ylabel('bits or questions'); ax.legend(loc='upper right')
fs.save(fig, 'ch01_pp_coin', params=dict(N=120))
# 5. additive uniform-noise channel output density (ch06)
y = np.linspace(-3.5, 3.5, 1401)
def dens(pm):  # pm over x=-2..2
    f = np.zeros_like(y)
    for xv, pv in zip(range(-2, 3), pm): f += pv*0.5*((y >= xv-1) & (y < xv+1))
    return f
def hY(pm):
    f = dens(pm); dy = y[1]-y[0]; m = f > 0; return -np.sum(f[m]*np.log2(f[m]))*dy
pa = [1/3, 0, 1/3, 0, 1/3]; pb = [.2]*5
fig, ax = plt.subplots()
ax.plot(y, dens(pa), 'k-', label=f'$X\\in\\{{-2,0,2\\}}$: $I={hY(pa)-1:.3f}$ bit')
ax.plot(y, dens(pb), 'r--', label=f'five equal masses: $I={hY(pb)-1:.3f}$ bit')
ax.set_ylim(0, 0.3); ax.set_xlabel('$y$'); ax.set_ylabel('output density $p_Y(y)$'); ax.legend(loc='upper right')
fs.save(fig, 'ch06_pp_unifnoise', params=dict(noise='U[-1,1]'))
print('unif', hY(pa)-1, hY(pb)-1, np.log2(3))
