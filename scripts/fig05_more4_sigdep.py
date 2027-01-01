import numpy as np, figstyle as fs
plt = fs.plt
s0, beta = 1.0, 0.25
xs = np.linspace(-18, 18, 181); ys = np.linspace(-36, 36, 721); dy = ys[1]-ys[0]
sig = s0*np.sqrt(1+beta*xs**2)
W = np.exp(-(ys[None, :]-xs[:, None])**2/(2*sig[:, None]**2))/np.sqrt(2*np.pi*sig[:, None]**2)*dy
W /= W.sum(1, keepdims=True)
def ba(s, it=600):
    p = np.full(len(xs), 1/len(xs))
    for _ in range(it):
        q = p @ W; D = (W*np.log2((W+1e-300)/(q+1e-300))).sum(1)
        p = p*np.exp2(D - s*xs**2); p /= p.sum()
    q = p @ W; D = (W*np.log2((W+1e-300)/(q+1e-300))).sum(1)
    return (p*xs**2).sum(), (p*D).sum(), p
Ps, Cs = [], []
for s in np.logspace(-2.3, 0.6, 22):
    P, c, p = ba(s); Ps.append(P); Cs.append(c)
Ps, Cs = np.array(Ps), np.array(Cs)
o = np.argsort(Ps); Ps, Cs = Ps[o], Cs[o]
P0 = np.linspace(0.05, 30, 200)
fig, ax = plt.subplots()
ax.semilogx(Ps, Cs, 'ko-', ms=3, label='true capacity (Blahut--Arimoto)')
ax.semilogx(P0, 0.5*np.log2(1+P0/(s0**2*(1+beta*P0))), 'r--', label=r'naive: average noise $\sigma_0^2(1+\beta P)$')
ax.semilogx(P0, 0.5*np.log2(1+P0/s0**2), 'b-.', label=r'naive: noise $\sigma_0^2$ only')
ax.set_xlabel('average signal power $P$ (units of $\\sigma_0^2$)'); ax.set_ylabel('bit per real use'); ax.set_xlim(0.05, 30); ax.set_ylim(0, 2); ax.legend(loc='upper left', fontsize=8)
fs.save(fig, 'ch05_more4_sigdep', params=dict(sigma0=s0, beta=beta))
for P in [1, 4, 10, 25]:
    i = np.argmin(abs(Ps-P)); print('P', Ps[i], 'C', Cs[i], 'naive avg', 0.5*np.log2(1+Ps[i]/(1+beta*Ps[i])), 'naive s0', 0.5*np.log2(1+Ps[i]))
P, c, p = ba(0.05); print('example s=0.05: P', P, 'C', c, 'p at |x|>8 mass', p[abs(xs)>8].sum(), 'support', xs[p>1e-3][[0,-1]])
print('limit 1/(2 beta)*...: P->inf naive avg', 0.5*np.log2(1+1/beta))
